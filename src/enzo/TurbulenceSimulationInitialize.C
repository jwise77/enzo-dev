/***********************************************************************
/
/  INITIALIZE A TURBULENCE SIMULATION
/
/  written by: Alexei Kritsuk
/  date:       January, 2004
/  modified1:
/
/  PURPOSE:  Initialize a turbulence simulation.  Reads in initial data
/            for the root grid.
/
/  DEFAULT:  Quasi-isothermal forced turbulence.
/            Requires RAREFACTION1 (or 0), defined in euler.src.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#ifdef USE_MPI
#include "mpi.h"
#ifdef USE_MPE
#include "mpe.h"
#endif /* USE_MPE */
#endif /* USE_MPI */

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "fortran.def"
#include "error.h"
#include "message.h"

/* function prototypes */

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, int N, int nums[]);
int CommunicationAllSumIntegerValues(int *Values, int Number);

/* Turbulence Parameters (that need to be shared) */

static Real TurbulenceSimulationInitialDensity = FLOAT_UNDEFINED;
static Real TurbulenceSimulationInitialDensityPerturbationAmplitude = FLOAT_UNDEFINED;
static Real TurbulenceSimulationInitialTemperature = FLOAT_UNDEFINED;
static Real TurbulenceSimulationInitialPressure = FLOAT_UNDEFINED;
static Real TurbulenceSimulationInitialMagneticField[3] = {5.0, 5.0, 5.0};

static char *TurbulenceSimulationDensityName = NULL;
static char *TurbulenceSimulationTotalEnergyName = NULL;
static char *TurbulenceSimulationGasPressureName = NULL;
static char *TurbulenceSimulationGasEnergyName = NULL;
static char *TurbulenceSimulationVelocityNames[MAX_DIMENSION];
static char *TurbulenceSimulationRandomForcingNames[MAX_DIMENSION];
static char *TurbulenceSimulationMagneticNames[MAX_DIMENSION];
static int TurbulenceSimulationSubgridsAreStatic = TRUE;
static int TurbulenceSimulationNumberOfInitialGrids = 1;

#define MAX_INITIAL_GRIDS 10

// Initializes a forced or decaying turbulence simulation on the host CPU from
// parameter-file defaults and optional external HDF5 initial-condition datasets.
//
// Governing Physics & Driving:
//   Supports hydro and MHD turbulence with optional solenoidal/general random
//   forcing. When RandomForcing is enabled and RandomForcingEdot < 0, sets the
//   energy injection rate using the Mac Low (1999, ApJ 524, 169) scaling
//   0.8 * (0.81 / BoxSize) * BoxMass * Vrms^3 with unit isothermal sound speed,
//   applying the empirical 0.8 factor calibrated for PPM solenoidal driving.
//
// Algorithm Steps:
//   Step 1: Initialize root-grid geometry defaults and emit startup config checks.
//   Step 2: Parse HDF5 field filenames and scalar/indexed parameters from fptr.
//   Step 3: Apply defaults, seed weak MHD field if unset, and set RandomForcingEdot.
//   Step 4: Initialize the root grid via TurbulenceSimulationInitializeGrid.
//   Step 5: Register the TurbulenceSimulation field schema globally.
//   Step 6: Write active parameters and dataset names to Outfptr and free scratch.
//
// Residency & MPI Invariants:
//   Host CPU only. All MPI ranks read fptr and configure the root grid; diagnostic
//   warnings and Outfptr parameter output execute only on ROOT_PROCESSOR.
int TurbulenceSimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
  // Step 1: Initialize local pointers, root-grid geometry defaults, and config checks.

  char line[MAX_LINE_LENGTH];
  int i, dim, gridnum = 0, ret;

  char *DensityName = NULL, *TotalEnergyName = NULL, *GasPressureName = NULL, *GasEnergyName = NULL,
       *VelocityNames[MAX_DIMENSION], *RandomForcingNames[MAX_DIMENSION],
       *MagneticNames[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    VelocityNames[dim] = NULL;
    RandomForcingNames[dim] = NULL;
    MagneticNames[dim] = NULL;
  }

  /* Set default parameters and names */

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    TurbulenceSimulationVelocityNames[dim] = NULL;

  int TurbulenceSimulationGridDimension[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  int TurbulenceSimulationGridLevel[MAX_INITIAL_GRIDS];
  FLOAT TurbulenceSimulationGridLeftEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  FLOAT TurbulenceSimulationGridRightEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  for (i = 0; i < MAX_INITIAL_GRIDS; i++)
    TurbulenceSimulationGridLevel[i] = 1;
  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    TurbulenceSimulationGridLeftEdge[0][dim] = DomainLeftEdge[dim];
    TurbulenceSimulationGridRightEdge[0][dim] = DomainRightEdge[dim];
    TurbulenceSimulationGridDimension[0][dim] = MetaData.TopGridDims[dim];
  }

  int InitialMagneticFieldDefined = FALSE;
  TurbulenceSimulationGridLevel[0] = 0;

  /* Error check. */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (DualEnergyFormalism == TRUE && HydroMethod != Zeus_Hydro)
      enzo::print(stderr, "TurbulenceSimulation: DualEnergyFormalism is ON.\n");
    if (!SelfGravity)
      enzo::print(stderr, "TurbulenceSimulation: SelfGravity is OFF\n");
    if (RandomForcing && HydroMethod == Zeus_Hydro) {
      enzo::print(stderr, "RandomForcing for Zeus hydro is not tested!\n");
      // ERROR_MESSAGE;
    }
  }

  // Step 2: Parse HDF5 field dataset names and turbulence parameters from fptr.

  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    // Read HDF5 initial-condition dataset names for hydro, forcing, and MHD fields.

    if (enzo::read_param_str(line, "TurbulenceSimulationDensityName", dummy, MAX_LINE_LENGTH) == 1)
      TurbulenceSimulationDensityName = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationTotalEnergyName", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationTotalEnergyName = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationGasPressureName", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationGasPressureName = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationGasEnergyName", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationGasEnergyName = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationVelocity1Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationVelocityNames[0] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationVelocity2Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationVelocityNames[1] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationVelocity3Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationVelocityNames[2] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationRandomForcing1Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      TurbulenceSimulationRandomForcingNames[0] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationRandomForcing2Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      TurbulenceSimulationRandomForcingNames[1] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationRandomForcing3Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      TurbulenceSimulationRandomForcingNames[2] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationMagnetic1Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationMagneticNames[0] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationMagnetic2Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationMagneticNames[1] = dummy;
    if (enzo::read_param_str(line, "TurbulenceSimulationMagnetic3Name", dummy, MAX_LINE_LENGTH) ==
        1)
      TurbulenceSimulationMagneticNames[2] = dummy;

    // Read thermodynamic defaults, multi-grid geometry overrides, and initial B-field.

    ret += enzo::read_param(line, "TurbulenceSimulationInitialTemperature",
                            TurbulenceSimulationInitialTemperature);
    ret += enzo::read_param(line, "TurbulenceSimulationInitialDensity",
                            TurbulenceSimulationInitialDensity);
    ret += enzo::read_param(line, "TurbulenceSimulationInitialPressure",
                            TurbulenceSimulationInitialPressure);
    ret += enzo::read_param(line, "TurbulenceSimulationInitialDensityPerturbationAmplitude",
                            TurbulenceSimulationInitialDensityPerturbationAmplitude);
    ret += enzo::read_param(line, "TurbulenceSimulationNumberOfInitialGrids",
                            TurbulenceSimulationNumberOfInitialGrids);
    ret += enzo::read_param(line, "TurbulenceSimulationSubgridsAreStatic",
                            TurbulenceSimulationSubgridsAreStatic);

    ret += enzo::read_param_indexed_array(line, "TurbulenceSimulationGridLeftEdge",
                                          TurbulenceSimulationGridLeftEdge);
    ret += enzo::read_param_indexed_array(line, "TurbulenceSimulationGridRightEdge",
                                          TurbulenceSimulationGridRightEdge);
    ret += enzo::read_param_indexed_array(line, "TurbulenceSimulationGridDimension",
                                          TurbulenceSimulationGridDimension);
    ret += enzo::read_param_indexed(line, "TurbulenceSimulationGridLevel",
                                    TurbulenceSimulationGridLevel);

    if (enzo::read_param_array(line, "TurbulenceSimulationInitialMagneticField",
                               TurbulenceSimulationInitialMagneticField, 3) > 0) {
      ret++;
      InitialMagneticFieldDefined = TRUE;
    }

    /* If the dummy char space was used, then make another. */

    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      dummy[0] = 0;
      ret++;
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TurbulenceSimulation") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* More error checking. */
  /* dcc removed in favor of in house generation.
  if (TurbulenceSimulationVelocityNames[0] == NULL) {
    ENZO_FAIL("Missing initial data.\n");
  }
  */
  if (CellFlaggingMethod[0] != 3)
    enzo::print(stderr, "TurbulenceSimulation: check CellFlaggingMethod.\n");

  // Step 3: Apply thermodynamic defaults, weak MHD seed field, and RandomForcingEdot.

  if (TurbulenceSimulationInitialDensity == FLOAT_UNDEFINED)
    TurbulenceSimulationInitialDensity = 1.0;
  if (TurbulenceSimulationInitialDensityPerturbationAmplitude == FLOAT_UNDEFINED)
    TurbulenceSimulationInitialDensityPerturbationAmplitude = 0.0;
  if (TurbulenceSimulationInitialTemperature == FLOAT_UNDEFINED &&
      TurbulenceSimulationInitialPressure == FLOAT_UNDEFINED) {
    TurbulenceSimulationInitialTemperature = 1.0;
  }

  if (enzo::hydro::is_mhd(HydroMethod)) {
    if (InitialMagneticFieldDefined != TRUE) {
      TurbulenceSimulationInitialMagneticField[0] = 1e-8;
      TurbulenceSimulationInitialMagneticField[1] = 1e-8;
      TurbulenceSimulationInitialMagneticField[2] = 1e-8;
    }
  }

  /* Check/define RandomForcing parameters [Mac Low 1999, ApJ 524, 169]. */

  if (RandomForcing)
    if (RandomForcingMachNumber <= 0.0) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print("Warning: RandomForcing is OFF\n");
      RandomForcing = 0;
    }

  /* If RandomForcingEdot is not set in the parameter file, get it
     from [MacLow1999] formula. Note: his formula is calibrated for
     general random forcing fields; coefficient 0.81 can potentially
     be inappropriate for a purely solenoidal forcing; also our
     Gamma is not quite 1.0. */

  if (RandomForcing && RandomForcingEdot < 0.0) {
    Real BoxSize = TurbulenceSimulationGridRightEdge[0][0] - TurbulenceSimulationGridLeftEdge[0][0];
    Real BoxMass = (BoxSize * BoxSize * BoxSize) * TurbulenceSimulationInitialDensity;
    Real Vrms = RandomForcingMachNumber / sqrt(1);  //Sound speed is one.
    RandomForcingEdot = 0.81 / BoxSize * BoxMass * Vrms * Vrms * Vrms;

    /* Approximate correction to the MacLow's factor (see eqs (7) - (8))
     for **this PPM implementation**. Seems to be OK for 64^3, 128^3 and 256^3
     Mach=3,6,10 simulations of **solenoidally** driven turbulence. */

    RandomForcingEdot *= 0.8;
  }

  if (RandomForcing)
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("RandomForcingEdot: {}\n", enzo::full_prec(RandomForcingEdot));

  // Step 4: Bind field dataset names and initialize the root grid structure.

  HierarchyEntry *GridsList;
  GridsList = &TopGrid;

  /* Initialize the root grid. */

  DensityName = TurbulenceSimulationDensityName;
  TotalEnergyName = TurbulenceSimulationTotalEnergyName;
  GasPressureName = TurbulenceSimulationGasPressureName;
  GasEnergyName = TurbulenceSimulationGasEnergyName;
  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    VelocityNames[dim] = TurbulenceSimulationVelocityNames[dim];
    RandomForcingNames[dim] = TurbulenceSimulationRandomForcingNames[dim];
    MagneticNames[dim] = TurbulenceSimulationMagneticNames[dim];
  }

  /* Initialize the root grid by reading in data. */

  int TotalRefinement =
      enzo::nint(enzo::pow(FLOAT(RefineBy), TurbulenceSimulationGridLevel[gridnum]));
  if (GridsList->GridData->TurbulenceSimulationInitializeGrid(
          TurbulenceSimulationInitialDensity,
          TurbulenceSimulationInitialDensityPerturbationAmplitude,
          TurbulenceSimulationInitialTemperature, TurbulenceSimulationInitialPressure,
          TurbulenceSimulationInitialMagneticField, MagneticNames, DensityName, TotalEnergyName,
          GasPressureName, GasEnergyName, VelocityNames, RandomForcingNames,
          TurbulenceSimulationSubgridsAreStatic, TotalRefinement) == FAIL) {
    ENZO_FAIL("Error in grid->TurbulenceSimulationInitializeGrid.\n");
  }

  /* Set boundary conditions if necessary. */

  // this will be done in EvolveHierarchy()

  // Step 5: Register TurbulenceSimulation field names and unit metadata.

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildTurbulenceSimulationFieldSchema(MetaData.TopGridRank));

  // Step 6: Write active parameters to Outfptr on ROOT_PROCESSOR and free scratch.
  // ATTENTION: printf %s on Sun fails if passed a NULL pointer.

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TurbulenceSimulationInitialDensity   = {:f}\n\n",
                TurbulenceSimulationInitialTemperature);
    enzo::print(Outfptr, "TurbulenceSimulationInitialDensityPerturbationAmplitude = {:f}\n\n",
                TurbulenceSimulationInitialDensityPerturbationAmplitude);

    enzo::print(Outfptr, "TurbulenceSimulationInitialTemperature   = {:f}\n\n",
                TurbulenceSimulationInitialTemperature);
    enzo::print(Outfptr, "TurbulenceSimulationInitialPressure   = {:f}\n\n",
                TurbulenceSimulationInitialPressure);

    // Emit non-null HDF5 dataset names so NULL pointers are never formatted.

    if (TurbulenceSimulationDensityName)
      enzo::print(Outfptr, "TurbulenceSimulationDensityName          = {}\n",
                  TurbulenceSimulationDensityName);
    if (TurbulenceSimulationTotalEnergyName)
      enzo::print(Outfptr, "TurbulenceSimulationTotalEnergyName      = {}\n",
                  TurbulenceSimulationTotalEnergyName);
    if (TurbulenceSimulationGasPressureName)
      enzo::print(Outfptr, "TurbulenceSimulationGasPressureName      = {}\n",
                  TurbulenceSimulationGasPressureName);
    if (TurbulenceSimulationGasEnergyName)
      enzo::print(Outfptr, "TurbulenceSimulationGasEnergyName        = {}\n",
                  TurbulenceSimulationGasEnergyName);
    enzo::print(Outfptr, "TurbulenceSimulationVelocity1Name        = {}\n",
                TurbulenceSimulationVelocityNames[0]);
    enzo::print(Outfptr, "TurbulenceSimulationVelocity2Name        = {}\n",
                TurbulenceSimulationVelocityNames[1]);
    enzo::print(Outfptr, "TurbulenceSimulationVelocity3Name        = {}\n",
                TurbulenceSimulationVelocityNames[2]);
    if (TurbulenceSimulationRandomForcingNames[0])
      enzo::print(Outfptr, "TurbulenceSimulationRandomForcing1Name = {}\n",
                  TurbulenceSimulationRandomForcingNames[0]);
    if (TurbulenceSimulationRandomForcingNames[1])
      enzo::print(Outfptr, "TurbulenceSimulationRandomForcing2Name = {}\n",
                  TurbulenceSimulationRandomForcingNames[1]);
    if (TurbulenceSimulationRandomForcingNames[2])
      enzo::print(Outfptr, "TurbulenceSimulationRandomForcing3Name = {}\n",
                  TurbulenceSimulationRandomForcingNames[2]);
  }

  /* Clean up. */

  delete[] dummy;

  return SUCCESS;
}

// Re-initializes level-0 grids on the host CPU after domain decomposition when
// ParallelRootGridIO is active. Reads HDF5 datasets into each local HierarchyEntry
// (passing TotalRefinement = -1 to trigger real disk I/O), appending ".<gridnum>"
// when TurbulenceSimulationNumberOfInitialGrids > 1. All MPI ranks run on their
// local TopGrid list; status messages print on ROOT_PROCESSOR.
int TurbulenceSimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData) {
  /* Declarations. */

  int dim, gridnum = 0;
  char *DensityName = NULL, *TotalEnergyName = NULL, *GasPressureName = NULL, *GasEnergyName = NULL,
       *VelocityNames[MAX_DIMENSION], *RandomForcingNames[MAX_DIMENSION],
       *MagneticNames[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    VelocityNames[dim] = NULL;
    RandomForcingNames[dim] = NULL;
    MagneticNames[dim] = NULL;
  }

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("TurbulenceSimulation: ReInitializing grid {}\n", gridnum);

  /* If there is more than one grid, add the grid number to the name. */

  if (TurbulenceSimulationNumberOfInitialGrids > 1) {
    if (TurbulenceSimulationDensityName) {
      DensityName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(DensityName, MAX_LINE_LENGTH, "{}.{}", TurbulenceSimulationDensityName,
                          gridnum);
    }
    if (TurbulenceSimulationTotalEnergyName) {
      TotalEnergyName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(TotalEnergyName, MAX_LINE_LENGTH, "{}.{}",
                          TurbulenceSimulationTotalEnergyName, gridnum);
    }
    if (TurbulenceSimulationGasPressureName) {
      GasPressureName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(GasPressureName, MAX_LINE_LENGTH, "{}.{}",
                          TurbulenceSimulationGasPressureName, gridnum);
    }
    if (TurbulenceSimulationGasEnergyName) {
      GasEnergyName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(GasEnergyName, MAX_LINE_LENGTH, "{}.{}",
                          TurbulenceSimulationGasEnergyName, gridnum);
    }
    // Format per-grid suffixed filenames for 3D velocity and random-forcing components.

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      if (TurbulenceSimulationVelocityNames[dim]) {
        VelocityNames[dim] = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(VelocityNames[dim], MAX_LINE_LENGTH, "{}.{}",
                            TurbulenceSimulationVelocityNames[dim], gridnum);
      }
      if (TurbulenceSimulationRandomForcingNames[dim]) {
        RandomForcingNames[dim] = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(RandomForcingNames[dim], MAX_LINE_LENGTH, "{}.{}",
                            TurbulenceSimulationRandomForcingNames[dim], gridnum);
      }
    }

  } else {
    DensityName = TurbulenceSimulationDensityName;
    TotalEnergyName = TurbulenceSimulationTotalEnergyName;
    GasPressureName = TurbulenceSimulationGasPressureName;
    GasEnergyName = TurbulenceSimulationGasEnergyName;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      VelocityNames[dim] = TurbulenceSimulationVelocityNames[dim];
      RandomForcingNames[dim] = TurbulenceSimulationRandomForcingNames[dim];
      MagneticNames[dim] = TurbulenceSimulationMagneticNames[dim];
    }
  }

  /* Call grid initializer.  Use TotalRefinement = -1 to flag real read. */

  int TotalRefinement = -1;

  /* Loop over level zero grid. */

  HierarchyEntry *Temp = TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->TurbulenceSimulationInitializeGrid(
            TurbulenceSimulationInitialDensity,
            TurbulenceSimulationInitialDensityPerturbationAmplitude,
            TurbulenceSimulationInitialTemperature, TurbulenceSimulationInitialPressure,
            TurbulenceSimulationInitialMagneticField, MagneticNames, DensityName, TotalEnergyName,
            GasPressureName, GasEnergyName, VelocityNames, RandomForcingNames,
            TurbulenceSimulationSubgridsAreStatic, TotalRefinement) == FAIL) {
      ENZO_FAIL("Error in grid->TurbulenceSimulationInitializeGrid.\n");
    }

    Temp = Temp->NextGridThisLevel;
  }

  return SUCCESS;
}
