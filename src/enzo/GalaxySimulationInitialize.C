/***********************************************************************
/
/  INITIALIZE A GALAXY SIMULATION
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:  Elizabeth Tasker, March 2004
/
/  PURPOSE:
/
/    Set up a number of spherical objects
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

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
#include "EnzoChemicalRegistry.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, double floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

int ReadEquilibriumTable(char *name, FLOAT Time);

// Purpose & pipeline role:
//   Initialize a 3D isolated galaxy disk (with optional gaseous halo, equilibrium chemistry
//   table, and ram-pressure-stripping ICM wind) by parsing GalaxySimulation* parameters,
//   converting wind values to code units, initializing the top grid and optional starting
//   AMR subgrids, setting exterior inflow boundaries, registering the field schema, echoing
//   parameters on rank 0, and synchronizing point-source gravity globals under MPI.
//
// Units & parameter conventions:
//   DiskScaleHeight{z,R}, TruncationRadius, and GasHaloScaleRadius are in Mpc; halo
//   rotation scale radius is in kpc and scale velocity in km/s; GasHaloDensity{,2} are in
//   g/cm^3; GasHaloCoreEntropy is in keV cm^2; temperatures are in K; masses are in Msun;
//   DiskRadius is in code length units. Deferred pending_*_z_solar overrides apply after
//   parsing so disk/halo metallicity order in the parameter file does not matter.
//
// Algorithm steps:
//   Step 1: Verify 3D rank, set parameter defaults, and parse GalaxySimulation* entries.
//   Step 2: Apply deferred metallicity overrides, sync DiskGravity NFW globals, load the
//     optional equilibrium chemistry table, and convert RPS wind inputs to code units.
//   Step 3: Initialize the top grid, default refinement mass thresholds, and optional
//     starting AMR hierarchy.
//   Step 4: Configure optional RPS wind exterior inflow boundaries and wind table.
//   Step 5: Release temporary equilibrium chemistry table arrays and register field schema.
//   Step 6: Echo active parameters on ROOT_PROCESSOR and broadcast point-source gravity
//     parameters across MPI ranks.
//
// MPI / ownership invariants:
//   All ranks read fptr and construct matching hierarchy metadata; only ROOT_PROCESSOR
//   writes Outfptr. Under USE_MPI, PointSourceGravityConstant and CoreRadius are broadcast
//   from ROOT_PROCESSOR after grid initialization so every rank shares identical values.
int GalaxySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, ExternalBoundary &Exterior) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, i;

  // Step 1: Verify 3D rank, initialize defaults, and parse GalaxySimulation* parameters.

  if (MetaData.TopGridRank != 3) {
    ENZO_VFAIL("Cannot do GalaxySimulation in {} dimension(s)\n", MetaData.TopGridRank)
  }

  /* set default parameters */

  double GalaxySimulationGasMass, GalaxySimulationGalaxyMass, GalaxySimulationCR,
      GalaxySimulationDiskTemperature, GalaxySimulationAngularMomentum[MAX_DIMENSION],
      GalaxySimulationUniformVelocity[MAX_DIMENSION], GalaxySimulationUniformDensity,
      GalaxySimulationEquilibrateChem;

  FLOAT GalaxySimulationDiskPosition[MAX_DIMENSION];

  double GalaxySimulationDiskRadius, GalaxySimulationDiskScaleHeightz,
      GalaxySimulationDiskScaleHeightR, GalaxySimulationTruncationRadius,
      GalaxySimulationDiskDensityCap;

  int GalaxySimulationDiskPressureBalance;

  double GalaxySimulationInitialTemperature, GalaxySimulationDarkMatterConcentrationParameter,
      GalaxySimulationInflowDensity;

  FLOAT GalaxySimulationInflowTime;

  int GalaxySimulationGasHalo;
  double GalaxySimulationGasHaloScaleRadius, GalaxySimulationGasHaloDensity,
      GalaxySimulationGasHaloDensity2, GalaxySimulationGasHaloTemperature,
      GalaxySimulationGasHaloAlpha, GalaxySimulationGasHaloZeta, GalaxySimulationGasHaloZeta2,
      GalaxySimulationGasHaloCoreEntropy, GalaxySimulationGasHaloRatio,
      GalaxySimulationGasHaloMetallicity, GalaxySimulationDiskMetallicityEnhancementFactor;
  char GalaxySimulationEquilibriumFile[MAX_LINE_LENGTH] = "equilibrium_table_50_027-Zsun.h5";

  int GalaxySimulationGasHaloRotation;
  double GalaxySimulationGasHaloRotationScaleVelocity, GalaxySimulationGasHaloRotationScaleRadius,
      GalaxySimulationGasHaloRotationIndex;

  int GalaxySimulationRefineAtStart, GalaxySimulationUseMetallicityField;

  /* Default Values */

  GalaxySimulationRefineAtStart = TRUE;
  GalaxySimulationUseMetallicityField = FALSE;
  GalaxySimulationInitialTemperature = 1000.0;
  GalaxySimulationDiskRadius = 0.2;            // CODE UNITS
  GalaxySimulationDiskTemperature = 1.e4;      // [K]
  GalaxySimulationDiskPressureBalance = 0;     // off
  GalaxySimulationDiskScaleHeightz = 325e-6;   // Mpc
  GalaxySimulationDiskScaleHeightR = 3500e-6;  // Mpc
  GalaxySimulationTruncationRadius = .026;     // [ Mpc ]
  GalaxySimulationDiskDensityCap = 0.0;
  GalaxySimulationDarkMatterConcentrationParameter = 12;
  GalaxySimulationGasMass = 4.0e10;
  GalaxySimulationGalaxyMass = 1.0e12;
  GalaxySimulationDiskTemperature = 1000.0;
  GalaxySimulationEquilibrateChem = 0;          // bool
  GalaxySimulationGasHalo = 0;                  // uniform halo w/ densicm and UniformTemperature
  GalaxySimulationGasHaloScaleRadius = .001;    // Mpc
  GalaxySimulationGasHaloDensity = 1.8e-27;     // cgs
  GalaxySimulationGasHaloDensity2 = 0.0;        // cgs
  GalaxySimulationGasHaloTemperature = 1.0e+6;  // Kelvin
  GalaxySimulationGasHaloAlpha = 2.0 / 3.0;     // unitless
  GalaxySimulationGasHaloZeta = 0;
  GalaxySimulationGasHaloZeta2 = 0;
  GalaxySimulationGasHaloCoreEntropy = 5.0;                // keV cm^2
  GalaxySimulationGasHaloRatio = 10;                       // ratio of cooling time to freefall time
  GalaxySimulationGasHaloMetallicity = 0.1;                // Zsun
  GalaxySimulationGasHaloRotation = 0;                     // off
  GalaxySimulationGasHaloRotationScaleVelocity = 180.0;    // km/s
  GalaxySimulationGasHaloRotationScaleRadius = 10.0;       // kpc
  GalaxySimulationGasHaloRotationIndex = 0.0;              // unitless
  GalaxySimulationDiskMetallicityEnhancementFactor = 3.0;  // w.r.t to halo metallicity
  GalaxySimulationInflowTime = -1;
  GalaxySimulationInflowDensity = 0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    GalaxySimulationDiskPosition[dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
    GalaxySimulationAngularMomentum[dim] = 0.0;
    GalaxySimulationUniformVelocity[dim] = 0.0;
  }
  GalaxySimulationUniformDensity = 1.0E-28;
  GalaxySimulationCR = .01;

  /* read input from file */
  double pending_disk_z_solar = -1.0;
  double pending_halo_z_solar = -1.0;
  bool has_pending_disk_z = false;
  bool has_pending_halo_z = false;
  char *filename_holder = new char[MAX_LINE_LENGTH];
  filename_holder[0] = 0;

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "GalaxySimulationRefineAtStart", GalaxySimulationRefineAtStart);
    ret += enzo::read_param(line, "GalaxySimulationUseMetallicityField",
                            GalaxySimulationUseMetallicityField);
    ret += enzo::read_param(line, "GalaxySimulationInitialTemperature",
                            GalaxySimulationInitialTemperature);
    ret += enzo::read_param(line, "GalaxySimulationUniformDensity", GalaxySimulationUniformDensity);
    ret += enzo::read_param_array(line, "GalaxySimulationUniformVelocity",
                                  GalaxySimulationUniformVelocity, 3);
    ret += enzo::read_param(line, "GalaxySimulationDiskRadius", GalaxySimulationDiskRadius);
    ret += enzo::read_param(line, "GalaxySimulationGalaxyMass", GalaxySimulationGalaxyMass);
    ret += enzo::read_param(line, "GalaxySimulationGasMass", GalaxySimulationGasMass);
    ret += enzo::read_param(line, "GalaxySimulationCR", GalaxySimulationCR);
    ret += enzo::read_param_array(line, "GalaxySimulationDiskPosition",
                                  GalaxySimulationDiskPosition, 3);
    ret += enzo::read_param(line, "GalaxySimulationDiskScaleHeightz",
                            GalaxySimulationDiskScaleHeightz);
    ret += enzo::read_param(line, "GalaxySimulationDiskScaleHeightR",
                            GalaxySimulationDiskScaleHeightR);
    ret += enzo::read_param(line, "GalaxySimulationTruncationRadius",
                            GalaxySimulationTruncationRadius);
    ret += enzo::read_param(line, "GalaxySimulationDiskDensityCap", GalaxySimulationDiskDensityCap);
    ret += enzo::read_param(line, "GalaxySimulationDarkMatterConcentrationParameter",
                            GalaxySimulationDarkMatterConcentrationParameter);
    ret +=
        enzo::read_param(line, "GalaxySimulationDiskTemperature", GalaxySimulationDiskTemperature);
    ret += enzo::read_param(line, "GalaxySimulationDiskPressureBalance",
                            GalaxySimulationDiskPressureBalance);
    ret +=
        enzo::read_param(line, "GalaxySimulationEquilibrateChem", GalaxySimulationEquilibrateChem);
    // Equilibrium table path uses a temporary buffer copied into the fixed array,
    // followed by gaseous halo profile, entropy, cooling-ratio, metallicity, and rotation.
    if (enzo::read_param_str(line, "GalaxySimulationEquilibriumFile", filename_holder,
                             MAX_LINE_LENGTH) == 1) {
      enzo::copy_str(GalaxySimulationEquilibriumFile, filename_holder);
      ret++;
    }
    ret += enzo::read_param(line, "GalaxySimulationGasHalo", GalaxySimulationGasHalo);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloScaleRadius",
                            GalaxySimulationGasHaloScaleRadius);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloDensity", GalaxySimulationGasHaloDensity);
    ret +=
        enzo::read_param(line, "GalaxySimulationGasHaloDensity2", GalaxySimulationGasHaloDensity2);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloTemperature",
                            GalaxySimulationGasHaloTemperature);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloAlpha", GalaxySimulationGasHaloAlpha);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloZeta", GalaxySimulationGasHaloZeta);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloZeta2", GalaxySimulationGasHaloZeta2);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloCoreEntropy",
                            GalaxySimulationGasHaloCoreEntropy);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloRatio", GalaxySimulationGasHaloRatio);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloMetallicity",
                            GalaxySimulationGasHaloMetallicity);
    ret +=
        enzo::read_param(line, "GalaxySimulationGasHaloRotation", GalaxySimulationGasHaloRotation);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloRotationScaleVelocity",
                            GalaxySimulationGasHaloRotationScaleVelocity);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloRotationScaleRadius",
                            GalaxySimulationGasHaloRotationScaleRadius);
    ret += enzo::read_param(line, "GalaxySimulationGasHaloRotationIndex",
                            GalaxySimulationGasHaloRotationIndex);
    ret += enzo::read_param(line, "GalaxySimulationDiskMetallicityEnhancementFactor",
                            GalaxySimulationDiskMetallicityEnhancementFactor);
    // Explicit disk/halo species fraction lists populate GlobalConfig(); solar metallicity
    // overrides are stashed in pending_*_z_solar and applied once parsing finishes.
    if (enzo::chem::ParseFractionListParam(line, "GalaxySimulationInitialSpeciesFractionsDisk",
                                           enzo::chem::GlobalConfig().galaxy_disk_fractions)) {
      ret++;
    }
    if (enzo::chem::ParseFractionListParam(line, "GalaxySimulationInitialSpeciesFractionsHalo",
                                           enzo::chem::GlobalConfig().galaxy_halo_fractions)) {
      ret++;
    }
    double disk_z_solar = -1.0;
    if (enzo::read_param(line, "GalaxySimulationInitialDiskMetallicity", disk_z_solar) == 1) {
      ret++;
      pending_disk_z_solar = disk_z_solar;
      has_pending_disk_z = true;
    }
    double halo_z_solar = -1.0;
    if (enzo::read_param(line, "GalaxySimulationInitialHaloMetallicity", halo_z_solar) == 1) {
      ret++;
      pending_halo_z_solar = halo_z_solar;
      has_pending_halo_z = true;
    }
    ret += enzo::read_param(line, "GalaxySimulationInflowTime", GalaxySimulationInflowTime);
    ret += enzo::read_param(line, "GalaxySimulationInflowDensity", GalaxySimulationInflowDensity);
    ret += enzo::read_param_array(line, "GalaxySimulationAngularMomentum",
                                  GalaxySimulationAngularMomentum, 3);

    /* if the line is suspicious, issue a warning */
    if (ret == 0 && strstr(line, "=") && line[0] != '#' && strstr(line, "GalaxySimulation") &&
        !strstr(line, "DiskGravityDarkMatter") && !strstr(line, "RPSWind") &&
        !strstr(line, "PreWind"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Apply deferred metallicity overrides, sync DiskGravity NFW globals, load the
  // optional equilibrium table, and convert RPS wind parameters from cgs to code units.
  if (has_pending_halo_z && pending_halo_z_solar >= 0.0) {
    GalaxySimulationGasHaloMetallicity = pending_halo_z_solar;
  }
  if (has_pending_disk_z && pending_disk_z_solar >= 0.0) {
    if (!(GalaxySimulationGasHaloMetallicity > 0.0)) {
      ENZO_FAIL(
          "GalaxySimulationInitialize: GalaxySimulationInitialDiskMetallicity requires a positive "
          "GalaxySimulationGasHaloMetallicity / GalaxySimulationInitialHaloMetallicity.\n");
    }
    GalaxySimulationDiskMetallicityEnhancementFactor =
        pending_disk_z_solar / GalaxySimulationGasHaloMetallicity;
  }

  // If using DiskGravity, make two GalaxySimulation parameters consistent
  if (DiskGravity > 0 && DiskGravityDarkMatterUseNFW) {
    GalaxySimulationGalaxyMass = DiskGravityDarkMatterMass;
    GalaxySimulationDarkMatterConcentrationParameter = DiskGravityDarkMatterConcentration;
  }

  if (GalaxySimulationEquilibrateChem)
    ReadEquilibriumTable(GalaxySimulationEquilibriumFile, MetaData.Time);

  delete[] filename_holder;

  /* fix wind values wrt units */
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* Convert RPS parameters to code units */
  GalaxySimulationRPSWindDensity = GalaxySimulationRPSWindDensity / DensityUnits;
  GalaxySimulationRPSWindPressure = GalaxySimulationRPSWindPressure / DensityUnits / LengthUnits /
                                    LengthUnits * TimeUnits * TimeUnits;
  GalaxySimulationRPSWindVelocity[0] = GalaxySimulationRPSWindVelocity[0] / LengthUnits * TimeUnits;
  GalaxySimulationRPSWindVelocity[1] = GalaxySimulationRPSWindVelocity[1] / LengthUnits * TimeUnits;
  GalaxySimulationRPSWindVelocity[2] = GalaxySimulationRPSWindVelocity[2] / LengthUnits * TimeUnits;
  GalaxySimulationRPSWindShockSpeed = GalaxySimulationRPSWindShockSpeed / LengthUnits * TimeUnits;
  GalaxySimulationRPSWindDelay = GalaxySimulationRPSWindDelay / TimeUnits;

  /* Align gaseous and stellar disks */
  if (DiskGravity > 0) {
    for (i = 0; i < MAX_DIMENSION; i++)
      DiskGravityAngularMomentum[i] = GalaxySimulationAngularMomentum[i];
  }  // end DiskGravity if

  if (enzo::chem::GlobalConfig().has_any_baryon_chemical_fields(MultiMetals)) {
    GalaxySimulationUseMetallicityField = TRUE;
  }

  // Step 3: Populate top grid, set default refinement mass thresholds, and optionally
  // refine the starting AMR hierarchy.

  if (TopGrid.GridData->GalaxySimulationInitializeGrid(
          GalaxySimulationDiskRadius, GalaxySimulationGalaxyMass, GalaxySimulationGasMass,
          GalaxySimulationDiskPosition, GalaxySimulationDiskScaleHeightz,
          GalaxySimulationDiskScaleHeightR, GalaxySimulationTruncationRadius,
          GalaxySimulationDiskDensityCap, GalaxySimulationDarkMatterConcentrationParameter,
          GalaxySimulationDiskTemperature, GalaxySimulationDiskPressureBalance,
          GalaxySimulationInitialTemperature, GalaxySimulationUniformDensity,
          GalaxySimulationEquilibrateChem, GalaxySimulationGasHalo,
          GalaxySimulationGasHaloScaleRadius, GalaxySimulationGasHaloDensity,
          GalaxySimulationGasHaloDensity2, GalaxySimulationGasHaloTemperature,
          GalaxySimulationGasHaloAlpha, GalaxySimulationGasHaloZeta, GalaxySimulationGasHaloZeta2,
          GalaxySimulationGasHaloCoreEntropy, GalaxySimulationGasHaloRatio,
          GalaxySimulationGasHaloMetallicity, GalaxySimulationGasHaloRotation,
          GalaxySimulationGasHaloRotationScaleVelocity, GalaxySimulationGasHaloRotationScaleRadius,
          GalaxySimulationGasHaloRotationIndex, GalaxySimulationDiskMetallicityEnhancementFactor,
          GalaxySimulationAngularMomentum, GalaxySimulationUniformVelocity,
          GalaxySimulationUseMetallicityField, GalaxySimulationInflowTime,
          GalaxySimulationInflowDensity, 0, GalaxySimulationCR) == FAIL) {
    ENZO_FAIL("Error in GalaxySimulationInitialize[Sub]Grid.");
  } else {
    TopGrid.GridData->_GalaxySimulationInitialization = 1;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  for (i = 0; i < MAX_FLAGGING_METHODS; i++) {
    enzo::init::SetDefaultMinMassForRefinement(MetaData, i);
  }

  /* If requested, refine the grid to the desired level. */

  if (GalaxySimulationRefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *subgrid, int child_level) {
          if (subgrid->GalaxySimulationInitializeGrid(
                  GalaxySimulationDiskRadius, GalaxySimulationGalaxyMass, GalaxySimulationGasMass,
                  GalaxySimulationDiskPosition, GalaxySimulationDiskScaleHeightz,
                  GalaxySimulationDiskScaleHeightR, GalaxySimulationTruncationRadius,
                  GalaxySimulationDiskDensityCap, GalaxySimulationDarkMatterConcentrationParameter,
                  GalaxySimulationDiskTemperature, GalaxySimulationDiskPressureBalance,
                  GalaxySimulationInitialTemperature, GalaxySimulationUniformDensity,
                  GalaxySimulationEquilibrateChem, GalaxySimulationGasHalo,
                  GalaxySimulationGasHaloScaleRadius, GalaxySimulationGasHaloDensity,
                  GalaxySimulationGasHaloDensity2, GalaxySimulationGasHaloTemperature,
                  GalaxySimulationGasHaloAlpha, GalaxySimulationGasHaloZeta,
                  GalaxySimulationGasHaloZeta2, GalaxySimulationGasHaloCoreEntropy,
                  GalaxySimulationGasHaloRatio, GalaxySimulationGasHaloMetallicity,
                  GalaxySimulationGasHaloRotation, GalaxySimulationGasHaloRotationScaleVelocity,
                  GalaxySimulationGasHaloRotationScaleRadius, GalaxySimulationGasHaloRotationIndex,
                  GalaxySimulationDiskMetallicityEnhancementFactor, GalaxySimulationAngularMomentum,
                  GalaxySimulationUniformVelocity, GalaxySimulationUseMetallicityField,
                  GalaxySimulationInflowTime, GalaxySimulationInflowDensity, child_level - 1,
                  GalaxySimulationCR) == FAIL) {
            ENZO_FAIL("Error in GalaxySimulationInitialize[Sub]Grid.");
          }
          subgrid->_GalaxySimulationInitialization = 1;
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (GalaxySimulationRefineAtStart)

  // Step 4: Configure optional RPS ICM wind exterior inflow boundaries and wind table.

  if (GalaxySimulationRPSWind > 0) {
    Exterior.Prepare(TopGrid.GridData);

    const int MAX_BNDRY_VARS = 6;
    Real InflowValue[MAX_BNDRY_VARS], Dummy[MAX_BNDRY_VARS];
    InflowValue[0] = GalaxySimulationRPSWindDensity;
    const Real wind_etherm =
        GalaxySimulationRPSWindPressure / (Gamma - 1.0) / GalaxySimulationRPSWindDensity;
    InflowValue[1] = wind_etherm;
    if (HydroMethod != 2) {
      InflowValue[1] = InflowValue[1] + 0.5 * (pow(GalaxySimulationRPSWindVelocity[0], 2) +
                                               pow(GalaxySimulationRPSWindVelocity[1], 2) +
                                               pow(GalaxySimulationRPSWindVelocity[2], 2));
    }
    InflowValue[2] = GalaxySimulationRPSWindVelocity[0];
    InflowValue[3] = GalaxySimulationRPSWindVelocity[1];
    InflowValue[4] = GalaxySimulationRPSWindVelocity[2];
    if (GalaxySimulationUseMetallicityField)
      InflowValue[5] = 1.0e-10;

    if (Exterior.InitializeExternalBoundaryFace(0, inflow, outflow, InflowValue, Dummy) == FAIL) {
      enzo::print(stderr, "Error in InitializeExternalBoundaryFace.\n");
      return FAIL;
    }
    if (MetaData.TopGridRank > 1)
      Exterior.InitializeExternalBoundaryFace(1, inflow, outflow, InflowValue, Dummy);
    if (MetaData.TopGridRank > 2)
      Exterior.InitializeExternalBoundaryFace(2, inflow, outflow, InflowValue, Dummy);
    Exterior.InitializeExternalBoundaryParticles(MetaData.ParticleBoundaryType);

    /* Set Global Variables for RPS Wind (see ExternalBoundary_SetGalaxySimulationBoundary.C)*/

    GalaxySimulationRPSWindDelay += TopGrid.GridData->ReturnTime();
    GalaxySimulationRPSWindTotalEnergy = wind_etherm;
    GalaxySimulationPreWindDensity = GalaxySimulationUniformDensity / DensityUnits;
    GalaxySimulationPreWindTotalEnergy =
        GalaxySimulationInitialTemperature / TemperatureUnits / ((Gamma - 1.0) * 0.6);
    GalaxySimulationPreWindVelocity[0] = 0.0;
    GalaxySimulationPreWindVelocity[1] = 0.0;
    GalaxySimulationPreWindVelocity[2] = 0.0;

    if (GalaxySimulationRPSWind == 2) {
      if (InitializeGalaxySimulationRPSWindTable() == FAIL) {
        ENZO_FAIL("Error in InitializeGalaxySimulationRPSWindTable.\n");
      }
    }
  }

  // Step 5: Release temporary equilibrium chemistry table arrays and register field schema.
  if (GalaxySimulationEquilibrateChem) {
    if (MultiSpecies) {
      delete[] EquilibriumTable.HI;
      delete[] EquilibriumTable.HII;
      delete[] EquilibriumTable.HeI;
      delete[] EquilibriumTable.HeII;
      delete[] EquilibriumTable.HeIII;
      delete[] EquilibriumTable.de;
      if (MultiSpecies > 1) {
        delete[] EquilibriumTable.HM;
        delete[] EquilibriumTable.H2I;
        delete[] EquilibriumTable.H2II;
      }
      if (MultiSpecies > 2) {
        delete[] EquilibriumTable.DI;
        delete[] EquilibriumTable.DII;
        delete[] EquilibriumTable.HDI;
      }
    }
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildGalaxySimulationFieldSchema(MetaData.TopGridRank,
                                                   GalaxySimulationUseMetallicityField != 0),
      false);

  // Step 6: Write active parameters on ROOT_PROCESSOR and broadcast gravity globals (MPI).

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "GalaxySimulationRefineAtStart      = {}\n",
                GalaxySimulationRefineAtStart);
    enzo::print(Outfptr, "GalaxySimulationUseMetallicityField          = {}\n",
                GalaxySimulationUseMetallicityField);
    enzo::print(Outfptr, "GalaxySimulationInitialTemperature = {}\n",
                enzo::full_prec(GalaxySimulationInitialTemperature));
    enzo::print(Outfptr, "GalaxySimulationUniformDensity = {}\n",
                enzo::full_prec(GalaxySimulationUniformDensity));
    enzo::print(Outfptr, "GalaxySimulationUniformVelocity    = {} {} {}\n",
                enzo::full_prec(GalaxySimulationUniformVelocity[0]),
                enzo::full_prec(GalaxySimulationUniformVelocity[1]),
                enzo::full_prec(GalaxySimulationUniformVelocity[2]));
    enzo::print(Outfptr, "GalaxySimulationDiskRadius = {}\n",
                enzo::full_prec(GalaxySimulationDiskRadius));
    enzo::print(Outfptr, "GalaxySimulationGalaxyMass = {}\n",
                enzo::full_prec(GalaxySimulationGalaxyMass));
    enzo::print(Outfptr, "GalaxySimulationGasMass = {}\n",
                enzo::full_prec(GalaxySimulationGasMass));
    enzo::print(Outfptr, "GalaxySimulationCR = {}\n", enzo::full_prec(GalaxySimulationCR));
    enzo::print(Outfptr, "GalaxySimulationDiskScaleHeightz = {}\n",
                enzo::full_prec(GalaxySimulationDiskScaleHeightz));
    enzo::print(Outfptr, "GalaxySimulationDiskScaleHeightR = {}\n",
                enzo::full_prec(GalaxySimulationDiskScaleHeightR));
    enzo::print(Outfptr, "GalaxySimulationTruncationRadius = {}\n",
                enzo::full_prec(GalaxySimulationTruncationRadius));
    enzo::print(Outfptr, "GalaxySimulationDarkMatterConcentrationParameter = {}\n",
                enzo::full_prec(GalaxySimulationDarkMatterConcentrationParameter));
    enzo::print(Outfptr, "GalaxySimulationDiskTemperature = {}\n",
                enzo::full_prec(GalaxySimulationDiskTemperature));
    // Gas halo profile, core entropy, metallicity, and disk enhancement factor.
    enzo::print(Outfptr, "GalaxySimulationGasHalo = {}\n", GalaxySimulationGasHalo);
    enzo::print(Outfptr, "GalaxySimulationGasHaloScaleRadius = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloScaleRadius));
    enzo::print(Outfptr, "GalaxySimulationGasHaloDensity = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloDensity));
    enzo::print(Outfptr, "GalaxySimulationGasHaloDensity2 = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloDensity2));
    enzo::print(Outfptr, "GalaxySimulationGasHaloTemperature = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloTemperature));
    enzo::print(Outfptr, "GalaxySimulationGasHaloAlpha = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloAlpha));
    enzo::print(Outfptr, "GalaxySimulationGasHaloZeta = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloZeta));
    enzo::print(Outfptr, "GalaxySimulationGasHaloZeta2 = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloZeta2));
    enzo::print(Outfptr, "GalaxySimulationGasHaloCoreEntropy = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloCoreEntropy));
    enzo::print(Outfptr, "GalaxySimulationGasHaloMetallicity = {}\n",
                enzo::full_prec(GalaxySimulationGasHaloMetallicity));
    enzo::print(Outfptr, "GalaxySimulationDiskMetallicityEnhancementFactor = {}\n",
                enzo::full_prec(GalaxySimulationDiskMetallicityEnhancementFactor));
    // Inflow settings, full-precision disk vectors, and optional species fraction lists.
    enzo::print(Outfptr, "GalaxySimulationInflowTime = {}\n",
                enzo::full_prec(GalaxySimulationInflowTime));
    enzo::print(Outfptr, "GalaxySimulationInflowDensity = {}\n",
                enzo::full_prec(GalaxySimulationInflowDensity));
    enzo::print(Outfptr, "GalaxySimulationDiskPosition = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, GalaxySimulationDiskPosition);
    enzo::print(Outfptr, "GalaxySimulationAngularMomentum = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, GalaxySimulationAngularMomentum);
    const auto &gcfg = enzo::chem::GlobalConfig();
    if (!gcfg.galaxy_disk_fractions.empty()) {
      enzo::write_param_array(Outfptr, "GalaxySimulationInitialSpeciesFractionsDisk",
                              gcfg.galaxy_disk_fractions.data(),
                              static_cast<int>(gcfg.galaxy_disk_fractions.size()));
    }
    if (!gcfg.galaxy_halo_fractions.empty()) {
      enzo::write_param_array(Outfptr, "GalaxySimulationInitialSpeciesFractionsHalo",
                              gcfg.galaxy_halo_fractions.data(),
                              static_cast<int>(gcfg.galaxy_halo_fractions.size()));
    }
  }

#ifdef USE_MPI

  // BWO: this forces the synchronization of the various point source gravity
  // parameters between processors.  If this is not done, things go to pieces!

  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Datatype DataType = enzo::mpi_type<Real>();
  MPI_Bcast(&PointSourceGravityConstant, 1, DataType, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(&PointSourceGravityCoreRadius, 1, DataType, ROOT_PROCESSOR, MPI_COMM_WORLD);

#endif

  return SUCCESS;
}
