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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "fortran.def"
#include "error.h"
#include "message.h"

/* function prototypes */

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
Eint CommunicationAllSumIntegerValues(Eint *Values, Eint Number);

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
static Eint TurbulenceSimulationSubgridsAreStatic = TRUE;
static Eint TurbulenceSimulationNumberOfInitialGrids = 1;

#define MAX_INITIAL_GRIDS 10

Eint TurbulenceSimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *Drive1Name = "DrivingField1";
  const char *Drive2Name = "DrivingField2";
  const char *Drive3Name = "DrivingField3";
  const char *GravPotName = "GravPotential";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint i, j, dim, gridnum = 0, ret;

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

  Eint TurbulenceSimulationGridDimension[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  Eint TurbulenceSimulationGridLevel[MAX_INITIAL_GRIDS];
  FLOAT TurbulenceSimulationGridLeftEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  FLOAT TurbulenceSimulationGridRightEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];
  for (i = 0; i < MAX_INITIAL_GRIDS; i++)
    TurbulenceSimulationGridLevel[i] = 1;
  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    TurbulenceSimulationGridLeftEdge[0][dim] = DomainLeftEdge[dim];
    TurbulenceSimulationGridRightEdge[0][dim] = DomainRightEdge[dim];
    TurbulenceSimulationGridDimension[0][dim] = MetaData.TopGridDims[dim];
  }

  Eint InitialMagneticFieldDefined = FALSE;
  TurbulenceSimulationGridLevel[0] = 0;

  Real TurbulenceSimulationSoundSpeed = 1.0;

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

  /* Read input from file. */

  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* Read parameters */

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

    ret += enzo::read_param(line, "TurbulenceSimulationInitialTemperature",
                            TurbulenceSimulationInitialTemperature);
    ret += enzo::read_param(line, "TurbulenceSimulationInitialDensity",
                            TurbulenceSimulationInitialDensity);
    ret += enzo::read_param(line, "TurbulenceSimulationSoundSpeed", TurbulenceSimulationSoundSpeed);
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

  /* If density(temperature, actually, c^2) is left unset, set it = 1. */

  if (TurbulenceSimulationInitialDensity == FLOAT_UNDEFINED)
    TurbulenceSimulationInitialDensity = 1.0;
  if (TurbulenceSimulationInitialDensityPerturbationAmplitude == FLOAT_UNDEFINED)
    TurbulenceSimulationInitialDensityPerturbationAmplitude = 0.0;
  if (TurbulenceSimulationInitialTemperature == FLOAT_UNDEFINED &&
      TurbulenceSimulationInitialPressure == FLOAT_UNDEFINED) {
    TurbulenceSimulationInitialTemperature = 1.0;
  }

  if (UseMHD) {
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

  /* -------------------------------------------------------------------- */
  /* Generate the root grid and set-up the hierarchy. */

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

  Eint TotalRefinement =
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

  /* set up field names and units */

  i = 0;
  DataLabel[i++] = DensName;
  if (EquationOfState == 0)
    DataLabel[i++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;
  DataLabel[i++] = Vel1Name;
  DataLabel[i++] = Vel2Name;
  DataLabel[i++] = Vel3Name;
  if (UseMHD) {
    DataLabel[i++] = BxName;
    DataLabel[i++] = ByName;
    DataLabel[i++] = BzName;
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = PhiName;
  }
  if (UseDrivingField && (HydroMethod == HD_RK || HydroMethod == MHD_RK)) {
    DataLabel[i++] = Drive1Name;
    DataLabel[i++] = Drive2Name;
    DataLabel[i++] = Drive3Name;
  }
  if (WritePotential)
    DataLabel[i++] = GravPotName;

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file.
     ATTENTION: printf %s on sun fails if passed a NULL pointer. */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TurbulenceSimulationInitialDensity   = {:f}\n\n",
                TurbulenceSimulationInitialTemperature);
    enzo::print(Outfptr, "TurbulenceSimulationInitialDensityPerturbationAmplitude = {:f}\n\n",
                TurbulenceSimulationInitialDensityPerturbationAmplitude);

    enzo::print(Outfptr, "TurbulenceSimulationInitialTemperature   = {:f}\n\n",
                TurbulenceSimulationInitialTemperature);
    enzo::print(Outfptr, "TurbulenceSimulationInitialPressure   = {:f}\n\n",
                TurbulenceSimulationInitialPressure);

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

  delete dummy;

  //set up field labels
  if (UseMHDCT == TRUE) {
    MHDLabel[0] = "BxF";
    MHDLabel[1] = "ByF";
    MHDLabel[2] = "BzF";

    MHDeLabel[0] = "Ex";
    MHDeLabel[1] = "Ey";
    MHDeLabel[2] = "Ez";

    MHDUnits[0] = "None";
    MHDUnits[1] = "None";
    MHDUnits[2] = "None";

    MHDeUnits[0] = "None";
    MHDeUnits[1] = "None";
    MHDeUnits[2] = "None";
  }

  return SUCCESS;
}

/* --------------------------------------------------------------------
   Re-call the initializer on level zero grids.  Used in case of
   ParallelRootGridIO. */

Eint TurbulenceSimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData) {
  /* Declarations. */

  Eint dim, gridnum = 0;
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

  Eint TotalRefinement = -1;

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
