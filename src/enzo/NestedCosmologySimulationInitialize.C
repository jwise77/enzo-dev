/***********************************************************************
/
/  INITIALIZE A COSMOLOGY SIMULATION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/  date:       July 2003
/
/  PURPOSE:  Initialize for cosmology simulations.  Reads in a number
/      of initial grids.  If more than one, then they are all numbered.
/      We currently assume that all are subgrids except the first.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file

#ifdef USE_MPI
#include "mpi.h"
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
#include "LevelHierarchy.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "fortran.def"
#include "CommunicationUtilities.h"
#include "phys_constants.h"

// Function prototypes

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

// Cosmology Parameters (that need to be shared)

static Real CosmologySimulationOmegaBaryonNow = 1.0;  // standard
static Real CosmologySimulationOmegaCDMNow = 0.0;     // no dark matter
static Real CosmologySimulationInitialTemperature = FLOAT_UNDEFINED;

static char *CosmologySimulationDensityName = NULL;
static char *CosmologySimulationTotalEnergyName = NULL;
static char *CosmologySimulationGasEnergyName = NULL;
static char *CosmologySimulationParticlePositionName = NULL;
static char *CosmologySimulationParticleVelocityName = NULL;
static char *CosmologySimulationParticleDisplacementName = NULL;
static char *CosmologySimulationParticleMassName = NULL;
static char *CosmologySimulationParticleTypeName = NULL;
static char *CosmologySimulationVelocityNames[MAX_DIMENSION];
static char *CosmologySimulationParticleVelocityNames[MAX_DIMENSION];
static char *CosmologySimulationParticlePositionNames[MAX_DIMENSION];
static char *CosmologySimulationParticleDisplacementNames[MAX_DIMENSION];

static Eint CosmologySimulationSubgridsAreStatic = TRUE;

static Real CosmologySimulationInitialFractionHII = 1.2e-5;
static Real CosmologySimulationInitialFractionHeII = 1.0e-14;
static Real CosmologySimulationInitialFractionHeIII = 1.0e-17;
static Real CosmologySimulationInitialFractionHM = 2.0e-9;
static Real CosmologySimulationInitialFractionH2I = 2.0e-20;
static Real CosmologySimulationInitialFractionH2II = 3.0e-14;
static Real CosmologySimulationInitialFractionMetal = 1.0e-10;
static Real CosmologySimulationInitialFractionMetalIa = 1.0e-12;
static Eint CosmologySimulationUseMetallicityField = FALSE;

static Eint CosmologySimulationManuallySetParticleMassRatio = FALSE;
static Real CosmologySimulationManualParticleMassRatio = 1.0;

static Eint CosmologySimulationCalculatePositions = FALSE;

static Real CosmologySimulationInitialUniformBField[MAX_DIMENSION];  // in proper Gauss

#define MAX_INITIAL_GRIDS 10

static Eint CosmologySimulationGridDimension[MAX_INITIAL_GRIDS][MAX_DIMENSION];
static Eint CosmologySimulationGridLevel[MAX_INITIAL_GRIDS];
static FLOAT CosmologySimulationGridLeftEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];
static FLOAT CosmologySimulationGridRightEdge[MAX_INITIAL_GRIDS][MAX_DIMENSION];

extern Eint MustCollectParticlesToLevelZero;

Eint NestedCosmologySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                         TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *ElectronName = "Electron_Density";
  const char *HIName = "HI_Density";
  const char *HIIName = "HII_Density";
  const char *HeIName = "HeI_Density";
  const char *HeIIName = "HeII_Density";
  const char *HeIIIName = "HeIII_Density";
  const char *HMName = "HM_Density";
  const char *H2IName = "H2I_Density";
  const char *H2IIName = "H2II_Density";
  const char *DIName = "DI_Density";
  const char *DIIName = "DII_Density";
  const char *HDIName = "HDI_Density";
  const char *GPotName = "Grav_Potential";
  const char *MetalName = "Metal_Density";
  const char *MetalIaName = "MetalSNIa_Density";
  const char *ForbidName = "ForbiddenRefinement";
  const char *MachName = "Mach";
  const char *PSTempName = "PreShock_Temperature";
  const char *PSDenName = "PreShock_Density";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *Phi_pName = "Phip";
  const char *RePsiName = "Re_Psi";
  const char *ImPsiName = "Im_Psi";
  const char *FDMDensityName = "FDMDensity";

  const char *ExtraNames[2] = {"Z_Field1", "Z_Field2"};

  // Declarations

  char line[MAX_LINE_LENGTH];
  Eint i, j, dim, gridnum, ret, SubgridsAreStatic, region;
  HierarchyEntry *Subgrid;

  char *DensityName = NULL, *TotalEnergyName = NULL, *GasEnergyName = NULL,
       *ParticlePositionName = NULL, *ParticleVelocityName = NULL, *ParticleDisplacementName = NULL,
       *ParticleMassName = NULL, *VelocityNames[MAX_DIMENSION], *ParticleTypeName = NULL,
       *ParticlePositionNames[MAX_DIMENSION], *ParticleVelocityNames[MAX_DIMENSION],
       *ParticleDisplacementNames[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    VelocityNames[dim] = NULL;
    ParticleVelocityNames[dim] = NULL;
    ParticlePositionNames[dim] = NULL;
    ParticleDisplacementNames[dim] = NULL;
    CosmologySimulationParticleVelocityNames[dim] = NULL;
    CosmologySimulationInitialUniformBField[dim] = 0.0;
    CosmologySimulationParticlePositionNames[dim] = NULL;
    CosmologySimulationParticleDisplacementNames[dim] = NULL;
  }

  // Set default parameters: parameters, names and subgrid info

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    CosmologySimulationVelocityNames[dim] = NULL;

  for (i = 0; i < MAX_INITIAL_GRIDS; i++)
    CosmologySimulationGridLevel[i] = 1;

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    CosmologySimulationGridLeftEdge[0][dim] = DomainLeftEdge[dim];
    CosmologySimulationGridRightEdge[0][dim] = DomainRightEdge[dim];
    CosmologySimulationGridDimension[0][dim] = MetaData.TopGridDims[dim];
  }

  CosmologySimulationGridLevel[0] = 0;

  // Error check

  if (!ComovingCoordinates) {
    ENZO_FAIL("ComovingCoordinates must be TRUE!\n");
  }

  if (DualEnergyFormalism == FALSE && HydroMethod != Zeus_Hydro)
    enzo::print(stderr, "CosmologySimulation: DualEnergyFormalism is off!\n");
  if (!SelfGravity)
    enzo::print(stderr, "CosmologySimulation: gravity is off!?!\n");

  // Read keyword input from file

  char *dummy = new char[MAX_LINE_LENGTH];

  dummy[0] = 0;

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "CosmologySimulationOmegaBaryonNow",
                            CosmologySimulationOmegaBaryonNow);
    ret += enzo::read_param(line, "CosmologySimulationOmegaCDMNow", CosmologySimulationOmegaCDMNow);
    ret += enzo::read_param(line, "CosmologySimulationInitialTemperature",
                            CosmologySimulationInitialTemperature);

    if (enzo::read_param_str(line, "CosmologySimulationDensityName", dummy, MAX_LINE_LENGTH) == 1)
      CosmologySimulationDensityName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationTotalEnergyName", dummy, MAX_LINE_LENGTH) ==
        1)
      CosmologySimulationTotalEnergyName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationGasEnergyName", dummy, MAX_LINE_LENGTH) == 1)
      CosmologySimulationGasEnergyName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity1Name", dummy, MAX_LINE_LENGTH) == 1)
      CosmologySimulationVelocityNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity2Name", dummy, MAX_LINE_LENGTH) == 1)
      CosmologySimulationVelocityNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity3Name", dummy, MAX_LINE_LENGTH) == 1)
      CosmologySimulationVelocityNames[2] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticlePositionName", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticlePositionName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocityName", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleVelocityName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacementName", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleDisplacementName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleMassName", dummy, MAX_LINE_LENGTH) ==
        1)
      CosmologySimulationParticleMassName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleTypeName", dummy, MAX_LINE_LENGTH) ==
        1)
      CosmologySimulationParticleTypeName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity1Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleVelocityNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity2Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleVelocityNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity3Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleVelocityNames[2] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement1Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleDisplacementNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement2Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleDisplacementNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement3Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      CosmologySimulationParticleDisplacementNames[2] = dummy;

    ret += enzo::read_param(line, "CosmologySimulationNumberOfInitialGrids",
                            CosmologySimulationNumberOfInitialGrids);
    ret += enzo::read_param(line, "CosmologySimulationSubgridsAreStatic",
                            CosmologySimulationSubgridsAreStatic);

    ret += enzo::read_param_indexed_array(line, "CosmologySimulationGridLeftEdge",
                                          CosmologySimulationGridLeftEdge);
    ret += enzo::read_param_indexed_array(line, "CosmologySimulationGridRightEdge",
                                          CosmologySimulationGridRightEdge);
    ret += enzo::read_param_indexed_array(line, "CosmologySimulationGridDimension",
                                          CosmologySimulationGridDimension);
    ret += enzo::read_param_indexed(line, "CosmologySimulationGridLevel",
                                    CosmologySimulationGridLevel);

    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHII",
                            CosmologySimulationInitialFractionHII);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHeII",
                            CosmologySimulationInitialFractionHeII);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHeIII",
                            CosmologySimulationInitialFractionHeIII);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHM",
                            CosmologySimulationInitialFractionHM);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionH2I",
                            CosmologySimulationInitialFractionH2I);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionH2II",
                            CosmologySimulationInitialFractionH2II);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionMetal",
                            CosmologySimulationInitialFractionMetal);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionMetalIa",
                            CosmologySimulationInitialFractionMetalIa);
    ret += enzo::read_param(line, "CosmologySimulationUseMetallicityField",
                            CosmologySimulationUseMetallicityField);

    ret += enzo::read_param(line, "CosmologySimulationManuallySetParticleMassRatio",
                            CosmologySimulationManuallySetParticleMassRatio);
    ret += enzo::read_param(line, "CosmologySimulationManualParticleMassRatio",
                            CosmologySimulationManualParticleMassRatio);

    ret += enzo::read_param(line, "CosmologySimulationCalculatePositions",
                            CosmologySimulationCalculatePositions);

    ret += enzo::read_param_array(line, "CosmologySimulationInitialUniformBField",
                                  CosmologySimulationInitialUniformBField, 3);

    // If the dummy char space was used, then make another

    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }

    // if the line is suspicious, issue a warning

    if (ret == 0 && strstr(line, "=") && strstr(line, "CosmologySimulation") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  // More error checking

  if (CosmologySimulationDensityName == NULL &&
      (CosmologySimulationParticlePositionName == NULL &&
       CosmologySimulationParticleDisplacementName == NULL &&
       !CosmologySimulationCalculatePositions)) {
    ENZO_FAIL("Missing initial data.\n");
  }

  if (CosmologySimulationDensityName != NULL && CellFlaggingMethod[0] != 2)
    enzo::print(stderr, "CosmologySimulation: check CellFlaggingMethod.\n");

  if (CosmologySimulationDensityName == NULL && CellFlaggingMethod[0] != 4)
    enzo::print(stderr, "CosmologySimulation: check CellFlaggingMethod.\n");

  if (CosmologySimulationNumberOfInitialGrids > MAX_INITIAL_GRIDS) {
    ENZO_FAIL("Too many InitialGrids! increase MAX_INITIAL_GRIDS\n");
  }

  if (CosmologySimulationDensityName == NULL && MultiSpecies + RadiativeCooling > 0) {
    enzo::print(stderr, "warning: no density field; setting MultiSpecies/RadiativeCooling = 0\n");
    MultiSpecies = RadiativeCooling = 0;
  }

  if (CosmologySimulationParticleVelocityNames[0] != NULL &&
      !CosmologySimulationCalculatePositions) {
    ENZO_FAIL(
        "CosmologySimulation: 1-component files only valid for use with "
        "CosmologySimulationCalculatePositions.\n");
  }

  if (Mu != 0.6) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = 0.6 assumed in initialization; setting mu = 0.6 for consistency.\n");
    Mu = 0.6;
  }

  // Copy Omega_DM to a global variable
  OmegaDarkMatterNow = CosmologySimulationOmegaCDMNow;

  // If temperature is left unset, set it assuming that T=550 K at z=200

  if (CosmologySimulationInitialTemperature == FLOAT_UNDEFINED)
    CosmologySimulationInitialTemperature =
        550.0 * enzo::pow((1.0 + InitialRedshift) / (1.0 + 200), 2);

  /* Convert from Gauss */
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       PressureUnits = 1., MagneticUnits = 1.;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  PressureUnits = DensityUnits * VelocityUnits * VelocityUnits;
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);

  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    if (CosmologySimulationInitialUniformBField[dim] != 0.0 && HydroMethod != 4 && HydroMethod != 6)
      ENZO_FAIL("UniformBField requested with a non-MHD solver. Please use one of the MHD solvers");
    CosmologySimulationInitialUniformBField[dim] /= MagneticUnits;
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("magnetic field: dim {}, {:f} {:e} \n", dim, MagneticUnits,
                  CosmologySimulationInitialUniformBField[dim]);
  }
  // Generate the grids and set-up the hierarchy

  HierarchyEntry *GridsList[MAX_INITIAL_GRIDS];
  GridsList[0] = &TopGrid;

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Start loop creating initial grid hierarchy entries, from one\n");

  for (gridnum = 1; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("Create hierarchy entry for initial grid {}\n", gridnum);

    // Create a spot in the hierarchy

    Subgrid = new HierarchyEntry;

    // Find where to put this new grid

    Eint ParentGrid = INT_UNDEFINED;

    for (i = 0; i < gridnum; i++)
      if (CosmologySimulationGridLevel[i] == CosmologySimulationGridLevel[gridnum] - 1)
        for (dim = 0; dim < MetaData.TopGridRank; dim++) {
          if (CosmologySimulationGridLeftEdge[gridnum][dim] <
                  CosmologySimulationGridLeftEdge[i][dim] ||
              CosmologySimulationGridRightEdge[gridnum][dim] >
                  CosmologySimulationGridRightEdge[i][dim])
            break;
          ParentGrid = i;
        }

    if (ParentGrid == INT_UNDEFINED) {
      ENZO_VFAIL("Grid {} has no valid parent.\n", gridnum)
    }

    // Insert this grid at the appropriate position in the subgrid chain

    GridsList[gridnum] = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = GridsList[ParentGrid]->NextGridNextLevel;
    Subgrid->ParentGrid = GridsList[ParentGrid];
    GridsList[ParentGrid]->NextGridNextLevel = Subgrid;

    // Error check for consistency and add ghost zones to dimension

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      FLOAT SubgridCellSize =
          (DomainRightEdge[dim] - DomainLeftEdge[dim]) /
          FLOAT(MetaData.TopGridDims[dim] *
                enzo::pow(FLOAT(RefineBy), CosmologySimulationGridLevel[gridnum]));

      if (debug1) {
        enzo::print("  {}\n", enzo::full_prec(SubgridCellSize));
        enzo::print("  {:g}\n", enzo::pow(FLOAT(RefineBy), CosmologySimulationGridLevel[gridnum]));
        enzo::print("  {} {}\n", MetaData.TopGridDims[dim], dim);
        enzo::print("  {} {}\n", enzo::full_prec(CosmologySimulationGridRightEdge[gridnum][dim]),
                    enzo::full_prec(CosmologySimulationGridLeftEdge[gridnum][dim]));
        enzo::print("  {}\n", enzo::nint((CosmologySimulationGridRightEdge[gridnum][dim] -
                                          CosmologySimulationGridLeftEdge[gridnum][dim]) /
                                         SubgridCellSize));
      }  // ENDIF debug1

      // Check if declared size matches left/right edges

      if (enzo::nint((CosmologySimulationGridRightEdge[gridnum][dim] -
                      CosmologySimulationGridLeftEdge[gridnum][dim]) /
                     SubgridCellSize) != CosmologySimulationGridDimension[gridnum][dim]) {
        enzo::print(stderr, "Subgrid inconsistency: grid {}, dim {}\n", gridnum, dim);
        enzo::print(stderr, " subgrid: {} -> {}, CellSize = {}\n",
                    enzo::full_prec(CosmologySimulationGridLeftEdge[gridnum][dim]),
                    enzo::full_prec(CosmologySimulationGridRightEdge[gridnum][dim]),
                    enzo::full_prec(SubgridCellSize));
        ENZO_FAIL("Subgrid Inconsistency!\n");
      }

      // Check if left/right edge fall on Parent cell boundary

      if (enzo::nint((CosmologySimulationGridLeftEdge[gridnum][dim] -
                      CosmologySimulationGridLeftEdge[ParentGrid][dim]) /
                     SubgridCellSize) %
                  RefineBy !=
              0 ||
          enzo::nint((CosmologySimulationGridRightEdge[gridnum][dim] -
                      CosmologySimulationGridLeftEdge[ParentGrid][dim]) /
                     SubgridCellSize) %
                  RefineBy !=
              0) {
        enzo::print(stderr, "Subgrid inconsistency: grid {}, dim {}\n", gridnum, dim);
        enzo::print(stderr, "left or right edges are not on parent cell edge.\n");
        ENZO_FAIL("Subgrid Inconsistency!\n");
      }

      // Add ghost zones

      CosmologySimulationGridDimension[gridnum][dim] += 2 * NumberOfGhostZones;

    }  // end of loop over dimensions

    // Create a new subgrid and initialize it

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(Subgrid->ParentGrid->GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, CosmologySimulationGridDimension[gridnum],
                                   CosmologySimulationGridLeftEdge[gridnum],
                                   CosmologySimulationGridRightEdge[gridnum], 0);

    // If subgrids are static, convert to static regions

    if (CosmologySimulationSubgridsAreStatic == TRUE) {
      for (region = 0; region < MAX_STATIC_REGIONS; region++)
        if (StaticRefineRegionLevel[region] == INT_UNDEFINED) {
          StaticRefineRegionLevel[region] = CosmologySimulationGridLevel[gridnum] - 1;
          for (dim = 0; dim < MetaData.TopGridRank; dim++) {
            StaticRefineRegionLeftEdge[region][dim] = CosmologySimulationGridLeftEdge[gridnum][dim];
            StaticRefineRegionRightEdge[region][dim] =
                CosmologySimulationGridRightEdge[gridnum][dim];
          }
          for (dim = MetaData.TopGridRank; dim < MAX_DIMENSION; dim++) {
            StaticRefineRegionLeftEdge[region][dim] = DomainLeftEdge[dim];
            StaticRefineRegionRightEdge[region][dim] = DomainRightEdge[dim];
          }
          break;
        }
      if (region == MAX_STATIC_REGIONS) {
        ENZO_FAIL("Increase number of static refine regions\n");
      }
    }

    // Remove ghost zones from dim

    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      CosmologySimulationGridDimension[gridnum][dim] -= 2 * NumberOfGhostZones;

  }  // end: loop over gridnums

  //---------------------------------------------------------------------------

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Start loop initializing generated grids, from zero\n");

  // Initialize the previously-generated grids

  for (gridnum = 0; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("RH: CosmologySimulation: Initializing grid {}\n", gridnum);

    // If there is more than one grid, add the grid number to the name

    if (CosmologySimulationNumberOfInitialGrids > 1) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print("CosmologySimulation: Initializing grid {}\n", gridnum);

      if (CosmologySimulationDensityName) {
        DensityName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(DensityName, MAX_LINE_LENGTH, "{}.{}", CosmologySimulationDensityName,
                            gridnum);
      }
      if (CosmologySimulationTotalEnergyName) {
        TotalEnergyName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(TotalEnergyName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationTotalEnergyName, gridnum);
      }
      if (CosmologySimulationGasEnergyName) {
        GasEnergyName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(GasEnergyName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationGasEnergyName, gridnum);
      }
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        if (CosmologySimulationVelocityNames[dim]) {
          VelocityNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(VelocityNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationVelocityNames[dim], gridnum);
        }
      if (CosmologySimulationParticlePositionName) {
        ParticlePositionName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticlePositionName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticlePositionName, gridnum);
      }
      if (CosmologySimulationParticleVelocityName) {
        ParticleVelocityName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleVelocityName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleVelocityName, gridnum);
      }
      if (CosmologySimulationParticleDisplacementName) {
        ParticleDisplacementName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleDisplacementName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleDisplacementName, gridnum);
      }
      if (CosmologySimulationParticleMassName) {
        ParticleMassName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleMassName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleMassName, gridnum);
      }
      if (CosmologySimulationParticleTypeName) {
        ParticleTypeName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleTypeName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleTypeName, gridnum);
      }
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        if (CosmologySimulationParticlePositionNames[dim]) {
          ParticlePositionNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticlePositionNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticlePositionNames[dim], gridnum);
        }
        if (CosmologySimulationParticleVelocityNames[dim]) {
          ParticleVelocityNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticleVelocityNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticleVelocityNames[dim], gridnum);
        }
        if (CosmologySimulationParticleDisplacementNames[dim]) {
          ParticleDisplacementNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticleDisplacementNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticleDisplacementNames[dim], gridnum);
        }
      }

    } else {
      DensityName = CosmologySimulationDensityName;
      TotalEnergyName = CosmologySimulationTotalEnergyName;
      GasEnergyName = CosmologySimulationGasEnergyName;
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        VelocityNames[dim] = CosmologySimulationVelocityNames[dim];
      ParticlePositionName = CosmologySimulationParticlePositionName;
      ParticleVelocityName = CosmologySimulationParticleVelocityName;
      ParticleDisplacementName = CosmologySimulationParticleDisplacementName;
      ParticleMassName = CosmologySimulationParticleMassName;
      ParticleTypeName = CosmologySimulationParticleTypeName;
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        ParticlePositionNames[dim] = CosmologySimulationParticlePositionNames[dim];
        ParticleVelocityNames[dim] = CosmologySimulationParticleVelocityNames[dim];
        ParticleDisplacementNames[dim] = CosmologySimulationParticleDisplacementNames[dim];
      }
    }

    // If there is a subgrid, use CosmologySimulationSubgridsAreStatic,
    // otherwise just set to false

    SubgridsAreStatic = (GridsList[gridnum]->NextGridNextLevel == NULL)
                            ? FALSE
                            : CosmologySimulationSubgridsAreStatic;

    // Initialize the grid by reading in (no) data

    Eint TotalRefinement =
        enzo::nint(enzo::pow(FLOAT(RefineBy), CosmologySimulationGridLevel[gridnum]));

    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("Call CSIG for gridnum {} with TR {} and Dname {}\n", gridnum, TotalRefinement,
                  DensityName);

    if (GridsList[gridnum]->GridData->NestedCosmologySimulationInitializeGrid(
            gridnum, CosmologySimulationOmegaBaryonNow, CosmologySimulationOmegaCDMNow,
            CosmologySimulationInitialTemperature, DensityName, TotalEnergyName, GasEnergyName,
            VelocityNames, ParticlePositionName, ParticleVelocityName, ParticleDisplacementName,
            ParticleMassName, ParticleTypeName, ParticleVelocityNames, ParticleDisplacementNames,
            SubgridsAreStatic, TotalRefinement, CosmologySimulationInitialFractionHII,
            CosmologySimulationInitialFractionHeII, CosmologySimulationInitialFractionHeIII,
            CosmologySimulationInitialFractionHM, CosmologySimulationInitialFractionH2I,
            CosmologySimulationInitialFractionH2II, CosmologySimulationInitialFractionMetal,
            CosmologySimulationInitialFractionMetalIa, CosmologySimulationUseMetallicityField,
            MetaData.NumberOfParticles, CosmologySimulationManuallySetParticleMassRatio,
            CosmologySimulationManualParticleMassRatio, CosmologySimulationCalculatePositions,
            CosmologySimulationGridLeftEdge[gridnum], CosmologySimulationGridRightEdge[gridnum],
            CosmologySimulationInitialUniformBField) == FAIL) {
      ENZO_FAIL("Error in grid->NestedCosmologySimulationInitializeGrid.\n");
    }

    // Initialize MustRefine particles if MustRefineParticlesCreateParticles is set.

    if (ParallelRootGridIO != TRUE && MustRefineParticlesCreateParticles == 1) {
      if (MustRefineParticlesRefineToLevel != -1) {
        if (MustRefineParticlesRightEdge[0] != 0.0 || MustRefineParticlesRightEdge[1] != 0.0 ||
            MustRefineParticlesRightEdge[2] != 0.0)
          GridsList[gridnum]->GridData->MustRefineParticlesFlagInRegion();
        if (MustRefineParticlesRightEdge[0] == 0.0 && MustRefineParticlesRightEdge[1] == 0.0 &&
            MustRefineParticlesRightEdge[2] == 0.0)
          GridsList[gridnum]->GridData->MustRefineParticlesFlagFromList();
      }
    }

    // Set boundary conditions if necessary

  }  // end loop over initial grids

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("End of loop over initial grids\n");

  //---------------------------------------------------------------------------

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set).
     Note: multiply MinimumMassForRefinement by the OmegaBaryonNow since the
     routine that uses this parameter only counts baryonic mass. */

  for (i = 0; i < MAX_FLAGGING_METHODS; i++) {
    if (MinimumMassForRefinement[i] == FLOAT_UNDEFINED) {
      MinimumMassForRefinement[i] = CosmologySimulationOmegaBaryonNow / OmegaMatterNow;
      if (CellFlaggingMethod[i] == 4)
        MinimumMassForRefinement[i] = CosmologySimulationOmegaCDMNow / OmegaMatterNow;

      MinimumMassForRefinement[i] *= MinimumOverDensityForRefinement[i];
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        MinimumMassForRefinement[i] *=
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
    }
  }

  // set up field names and units

  i = 0;
  DataLabel[i++] = DensName;

  DataLabel[i++] = Vel1Name;
  if (MetaData.TopGridRank > 1 || (HydroMethod == MHD_RK) || (HydroMethod == HD_RK))
    DataLabel[i++] = Vel2Name;
  if (MetaData.TopGridRank > 2 || (HydroMethod == MHD_RK) || (HydroMethod == HD_RK))
    DataLabel[i++] = Vel3Name;
  DataLabel[i++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = BxName;
    DataLabel[i++] = ByName;
    DataLabel[i++] = BzName;
    DataLabel[i++] = PhiName;
    if (UsePoissonDivergenceCleaning) {
      DataLabel[i++] = Phi_pName;
    }
  }
  if (MultiSpecies) {
    DataLabel[i++] = ElectronName;
    DataLabel[i++] = HIName;
    DataLabel[i++] = HIIName;
    DataLabel[i++] = HeIName;
    DataLabel[i++] = HeIIName;
    DataLabel[i++] = HeIIIName;
    if (MultiSpecies > 1) {
      DataLabel[i++] = HMName;
      DataLabel[i++] = H2IName;
      DataLabel[i++] = H2IIName;
    }
    if (MultiSpecies > 2) {
      DataLabel[i++] = DIName;
      DataLabel[i++] = DIIName;
      DataLabel[i++] = HDIName;
    }
  }

  if (CosmologySimulationUseMetallicityField) {
    DataLabel[i++] = MetalName;
    if (StarMakerTypeIaSNe)
      DataLabel[i++] = MetalIaName;
    if (MultiMetals) {
      DataLabel[i++] = ExtraNames[0];
      DataLabel[i++] = ExtraNames[1];
    }
  }

  if (STARMAKE_METHOD(COLORED_POP3_STAR)) {
    DataLabel[i++] = ForbidName;
  }

  if (WritePotential)
    DataLabel[i++] = GPotName;

  if (ShockMethod) {
    DataLabel[i++] = MachName;
    if (StorePreShockFields) {
      DataLabel[i++] = PSTempName;
      DataLabel[i++] = PSDenName;
    }
  }

  // real and imaginary part of wave function
  if (QuantumPressure) {
    DataLabel[i++] = (char *)RePsiName;
    DataLabel[i++] = (char *)ImPsiName;
    DataLabel[i++] = (char *)FDMDensityName;
  }

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  // Write parameters to parameter output file

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "CosmologySimulationOmegaBaryonNow       = {:f}\n",
                CosmologySimulationOmegaBaryonNow);
    enzo::print(Outfptr, "CosmologySimulationOmegaCDMNow          = {:f}\n",
                CosmologySimulationOmegaCDMNow);
    enzo::print(Outfptr, "CosmologySimulationInitialTemperature   = {:f}\n\n",
                CosmologySimulationInitialTemperature);

    enzo::print(Outfptr, "CosmologySimulationDensityName          = {}\n",
                CosmologySimulationDensityName);
    if (CosmologySimulationTotalEnergyName)
      enzo::print(Outfptr, "CosmologySimulationTotalEnergyName      = {}\n",
                  CosmologySimulationTotalEnergyName);
    if (CosmologySimulationGasEnergyName)
      enzo::print(Outfptr, "CosmologySimulationGasEnergyName        = {}\n",
                  CosmologySimulationGasEnergyName);
    enzo::print(Outfptr, "CosmologySimulationVelocity1Name        = {}\n",
                CosmologySimulationVelocityNames[0]);
    enzo::print(Outfptr, "CosmologySimulationVelocity2Name        = {}\n",
                CosmologySimulationVelocityNames[1]);
    enzo::print(Outfptr, "CosmologySimulationVelocity3Name        = {}\n",
                CosmologySimulationVelocityNames[2]);
    if (CosmologySimulationParticlePositionName)
      enzo::print(Outfptr, "CosmologySimulationParticlePositionName = {}\n",
                  CosmologySimulationParticlePositionName);
    if (CosmologySimulationParticleVelocityName)
      enzo::print(Outfptr, "CosmologySimulationParticleVelocityName = {}\n",
                  CosmologySimulationParticleVelocityName);
    if (CosmologySimulationParticleDisplacementName)
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacementName = {}\n",
                  CosmologySimulationParticleDisplacementName);
    if (CosmologySimulationParticleMassName)
      enzo::print(Outfptr, "CosmologySimulationParticleMassName     = {}\n",
                  CosmologySimulationParticleMassName);
    if (CosmologySimulationParticleTypeName)
      enzo::print(Outfptr, "CosmologySimulationParticleTypeName     = {}\n\n",
                  CosmologySimulationParticleTypeName);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity1Name = {}\n",
                CosmologySimulationVelocityNames[0]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity2Name = {}\n",
                CosmologySimulationVelocityNames[1]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity3Name = {}\n",
                CosmologySimulationVelocityNames[2]);
    if (CosmologySimulationParticleDisplacementNames[0]) {
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement1Name = {}\n",
                  CosmologySimulationParticleDisplacementNames[0]);
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement2Name = {}\n",
                  CosmologySimulationParticleDisplacementNames[1]);
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement3Name = {}\n",
                  CosmologySimulationParticleDisplacementNames[2]);
    }
    enzo::print(Outfptr, "CosmologySimulationNumberOfInitialGrids = {}\n",
                CosmologySimulationNumberOfInitialGrids);
    enzo::print(Outfptr, "CosmologySimulationSubgridsAreStatic    = {}\n",
                CosmologySimulationSubgridsAreStatic);
    enzo::print(Outfptr, "CosmologySimulationCalculatePositions   = {}\n",
                CosmologySimulationCalculatePositions);

    for (gridnum = 1; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
      enzo::print(Outfptr, "CosmologySimulationGridLeftEdge[{}]     = ", gridnum);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, CosmologySimulationGridLeftEdge[gridnum]);
      enzo::print(Outfptr, "CosmologySimulationGridRightEdge[{}]    = ", gridnum);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, CosmologySimulationGridRightEdge[gridnum]);
      enzo::print(Outfptr, "CosmologySimulationGridDimension[{}]    = ", gridnum);
      WriteListOfInts(Outfptr, MetaData.TopGridRank, CosmologySimulationGridDimension[gridnum]);
    }

    enzo::print(Outfptr, "\n");

    enzo::print(Outfptr, "CosmologySimulationInitialFractionHII   = {:g}\n",
                CosmologySimulationInitialFractionHII);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionHeII  = {:g}\n",
                CosmologySimulationInitialFractionHeII);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionHeIII = {:g}\n",
                CosmologySimulationInitialFractionHeIII);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionHM    = {:g}\n",
                CosmologySimulationInitialFractionHM);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionH2I   = {:g}\n",
                CosmologySimulationInitialFractionH2I);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionH2II  = {:g}\n",
                CosmologySimulationInitialFractionH2II);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionMetal = {:g}\n",
                CosmologySimulationInitialFractionMetal);
    enzo::print(Outfptr, "CosmologySimulationInitialFractionMetalIa = {:g}\n",
                CosmologySimulationInitialFractionMetalIa);
    enzo::print(Outfptr, "CosmologySimulationUseMetallicityField  = {}\n\n",
                CosmologySimulationUseMetallicityField);

    Real CSBField[MAX_DIMENSION];  // in proper Gauss
    for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
      CSBField[dim] = CosmologySimulationInitialUniformBField[dim] * MagneticUnits;
    enzo::print(Outfptr, "CosmologySimulationInitialUniformBField = ");
    WriteListOfFloats(Outfptr, 3, CSBField);
  }

  // Clean up

  delete[] dummy;

  return SUCCESS;
}

void NestedRecursivelySetParticleCount(HierarchyEntry *GridPoint, PINT *Count);

// Re-call the initializer on level zero grids.
// Used in case of ParallelRootGridIO.

Eint NestedCosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData) {
  Eint dim, gridnum = 0;

  HierarchyEntry *CurrentGrid;
  HierarchyEntry *Temp;

  char *DensityName = NULL, *TotalEnergyName = NULL, *GasEnergyName = NULL,
       *ParticlePositionName = NULL, *ParticleVelocityName = NULL, *ParticleDisplacementName = NULL,
       *ParticleMassName = NULL, *VelocityNames[MAX_DIMENSION], *ParticleTypeName = NULL,
       *ParticleVelocityNames[MAX_DIMENSION], *ParticleDisplacementNames[MAX_DIMENSION],
       *ParticlePositionNames[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ParticleVelocityNames[dim] = NULL;
    ParticlePositionNames[dim] = NULL;
    ParticleDisplacementNames[dim] = NULL;
    VelocityNames[dim] = NULL;
  }

  CurrentGrid = TopGrid;

  /* Loop over initial grids and reinitialize each one. */

  PINT ParticleCount = 0;
  for (gridnum = 0; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("NestedCosmologySimulation: ReInitializing grid {}\n", gridnum);

    // If there is more than one grid, add the grid number to the name

    if (CosmologySimulationNumberOfInitialGrids > 1) {
      if (CosmologySimulationDensityName) {
        DensityName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(DensityName, MAX_LINE_LENGTH, "{}.{}", CosmologySimulationDensityName,
                            gridnum);
      }
      if (CosmologySimulationTotalEnergyName) {
        TotalEnergyName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(TotalEnergyName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationTotalEnergyName, gridnum);
      }
      if (CosmologySimulationGasEnergyName) {
        GasEnergyName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(GasEnergyName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationGasEnergyName, gridnum);
      }

      for (dim = 0; dim < MAX_DIMENSION; dim++)
        if (CosmologySimulationVelocityNames[dim]) {
          VelocityNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(VelocityNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationVelocityNames[dim], gridnum);
        }

      if (CosmologySimulationParticlePositionName) {
        ParticlePositionName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticlePositionName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticlePositionName, gridnum);
      }
      if (CosmologySimulationParticleDisplacementName) {
        ParticleDisplacementName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleDisplacementName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleDisplacementName, gridnum);
      }
      if (CosmologySimulationParticleVelocityName) {
        ParticleVelocityName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleVelocityName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleVelocityName, gridnum);
      }
      if (CosmologySimulationParticleMassName) {
        ParticleMassName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleMassName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleMassName, gridnum);
      }
      if (CosmologySimulationParticleTypeName) {
        ParticleTypeName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ParticleTypeName, MAX_LINE_LENGTH, "{}.{}",
                            CosmologySimulationParticleTypeName, gridnum);
      }
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        if (CosmologySimulationParticleVelocityNames[dim]) {
          ParticleVelocityNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticleVelocityNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticleVelocityNames[dim], gridnum);
        }
        if (CosmologySimulationParticlePositionNames[dim]) {
          ParticlePositionNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticlePositionNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticlePositionNames[dim], gridnum);
        }
        if (CosmologySimulationParticleDisplacementNames[dim]) {
          ParticleDisplacementNames[dim] = new char[MAX_LINE_LENGTH];
          enzo::format_to_buf(ParticleDisplacementNames[dim], MAX_LINE_LENGTH, "{}.{}",
                              CosmologySimulationParticleDisplacementNames[dim], gridnum);
        }
      }

    } else {
      DensityName = CosmologySimulationDensityName;
      TotalEnergyName = CosmologySimulationTotalEnergyName;
      GasEnergyName = CosmologySimulationGasEnergyName;
      for (dim = 0; dim < MAX_DIMENSION; dim++)
        VelocityNames[dim] = CosmologySimulationVelocityNames[dim];
      ParticlePositionName = CosmologySimulationParticlePositionName;
      ParticleDisplacementName = CosmologySimulationParticleDisplacementName;
      ParticleVelocityName = CosmologySimulationParticleVelocityName;
      ParticleMassName = CosmologySimulationParticleMassName;
      ParticleTypeName = CosmologySimulationParticleTypeName;
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        ParticleVelocityNames[dim] = CosmologySimulationParticleVelocityNames[dim];
        ParticlePositionNames[dim] = CosmologySimulationParticlePositionNames[dim];
        ParticleDisplacementNames[dim] = CosmologySimulationParticleDisplacementNames[dim];
      }
    }

    // If there is a subgrid, use CosmologySimulationSubgridsAreStatic,
    // otherwise just set to false

    Eint SubgridsAreStatic =
        (CurrentGrid->NextGridNextLevel == NULL) ? FALSE : CosmologySimulationSubgridsAreStatic;

    // Call grid initializer.  Use TotalRefinement = -1 to flag real read

    Eint TotalRefinement = -1;

    // Loop over all grids on this level

    Temp = CurrentGrid;
    while (Temp != NULL) {
      if (Temp->GridData->NestedCosmologySimulationInitializeGrid(
              gridnum, CosmologySimulationOmegaBaryonNow, CosmologySimulationOmegaCDMNow,
              CosmologySimulationInitialTemperature, DensityName, TotalEnergyName, GasEnergyName,
              VelocityNames, ParticlePositionName, ParticleVelocityName, ParticleDisplacementName,
              ParticleMassName, ParticleTypeName, ParticleVelocityNames, ParticleDisplacementNames,
              SubgridsAreStatic, TotalRefinement, CosmologySimulationInitialFractionHII,
              CosmologySimulationInitialFractionHeII, CosmologySimulationInitialFractionHeIII,
              CosmologySimulationInitialFractionHM, CosmologySimulationInitialFractionH2I,
              CosmologySimulationInitialFractionH2II, CosmologySimulationInitialFractionMetal,
              CosmologySimulationInitialFractionMetalIa, CosmologySimulationUseMetallicityField,
              ParticleCount, CosmologySimulationManuallySetParticleMassRatio,
              CosmologySimulationManualParticleMassRatio, CosmologySimulationCalculatePositions,
              CosmologySimulationGridLeftEdge[gridnum], CosmologySimulationGridRightEdge[gridnum],
              CosmologySimulationInitialUniformBField) == FAIL) {
        ENZO_FAIL("Error in grid->NestedCosmologySimulationInitializeGrid.\n");
      }

      //Initialize MustRefine particles if MustRefineParticlesCreateParticles is set.

      if (MustRefineParticlesCreateParticles == 1) {
        if (MustRefineParticlesRefineToLevel != -1) {
          if (MustRefineParticlesRightEdge[0] != 0.0 || MustRefineParticlesRightEdge[1] != 0.0 ||
              MustRefineParticlesRightEdge[2] != 0.0)
            Temp->GridData->MustRefineParticlesFlagInRegion();
          if (MustRefineParticlesRightEdge[0] == 0.0 && MustRefineParticlesRightEdge[1] == 0.0 &&
              MustRefineParticlesRightEdge[2] == 0.0)
            Temp->GridData->MustRefineParticlesFlagFromList();
        }
      }

      Temp = Temp->NextGridThisLevel;
    }  // end: loop over grids on this level

    // Go down to the grid(s) on the next level

    CurrentGrid = CurrentGrid->NextGridNextLevel;

    CommunicationBarrier();

  }  // end loop over initial grid levels

  // Create tracer particles (on top grid)

  if (TracerParticleCreationSpacing > 0) {
    // Not sure if this works.
    if (ParallelRootGridIO)
      enzo::print("Warning: Tracer particles with parallel IO not tested.\n");

    PINT DummyNumberOfParticles = 0;

    Temp = TopGrid;
    while (Temp != NULL) {
      if (Temp->GridData->TracerParticleCreateParticles(
              TracerParticleCreationLeftEdge, TracerParticleCreationRightEdge,
              TracerParticleCreationSpacing, DummyNumberOfParticles) == FAIL) {
        ENZO_FAIL("Error in grid->TracerParticleCreateParticles\n");
      }

      Temp = Temp->NextGridThisLevel;
    }

  }  // end: if (TracerParticleCreationSpacing > 0)

  // Get the global particle count

  Eint LocalNumberOfParticles;
  ;
  ParticleCount = 0;

  CurrentGrid = TopGrid;
  while (CurrentGrid != NULL) {
    Temp = CurrentGrid;
    while (Temp != NULL) {
      LocalNumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
      // printf("OldLocalParticleCount: %" ISYM"\n", LocalNumberOfParticles );

#ifdef USE_MPI
      CommunicationAllReduceValues(&LocalNumberOfParticles, 1, MPI_SUM);
#endif /* USE_MPI */
      Temp->GridData->SetNumberOfParticles(LocalNumberOfParticles);

      //LocalNumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
      // printf("NewLocalParticleCount: %" ISYM"\n", LocalNumberOfParticles );
      ParticleCount += LocalNumberOfParticles;

      Temp = Temp->NextGridThisLevel;
    }

    CurrentGrid = CurrentGrid->NextGridNextLevel;
  }

  // Loop over grids and set particle ID number.
  // This is done for ring IO but is not necessary for regular IO
  //  (particle IDs are set during read and do not depend on grid distribution)

  if (ParallelParticleIO || CosmologySimulationCalculatePositions) {
    Temp = TopGrid;
    ParticleCount = 0;

    NestedRecursivelySetParticleCount(Temp, &ParticleCount);

  } else {
    /* This forces RebuildHierarchy to collect the particles the first
       time it is called. Otherwise, particles are not in their correct
       processor and Rebuild fails. */

    MustCollectParticlesToLevelZero = TRUE;
  }

  if (debug)
    enzo::print("FinalParticleCount = {}\n", ParticleCount);

  MetaData.NumberOfParticles = ParticleCount;

  /* Now set the grids' parents correctly instead of having all of the
     siblings have the same parent.  Before this left the work for
     RebuildHierarchy, which will send all of the regions and
     particles back to one processor! */

  bool match;
  Eint level, Rank, TempDims[MAX_DIMENSION];
  FLOAT GridCenter[MAX_DIMENSION];
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  LevelHierarchyEntry *CArray, *PArray;
  HierarchyEntry *Current, *Parent;  // For convenience
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT LeftParent[MAX_DIMENSION], RightParent[MAX_DIMENSION];

  // Level arrays are convenient
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    LevelArray[level] = NULL;
  AddLevel(LevelArray, TopGrid, 0);

  /* Now that we have the pointers stored in LevelArray, let's reset
     all of the hierarchy pointers (except for the level-0
     NextGridThisLevel) */

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (CArray = LevelArray[level]; CArray; CArray = CArray->NextGridThisLevel) {
      if (level > 0)
        CArray->GridHierarchyEntry->NextGridThisLevel = NULL;
      CArray->GridHierarchyEntry->NextGridNextLevel = NULL;
      CArray->GridHierarchyEntry->ParentGrid = NULL;
    }  // ENDFOR grids
  }  // ENDFOR level

  // Loop over all child grids, looking for parents
  for (level = 1; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (CArray = LevelArray[level]; CArray; CArray = CArray->NextGridThisLevel) {
      Current = CArray->GridHierarchyEntry;
      Current->GridData->ReturnGridInfo(&Rank, TempDims, LeftEdge, RightEdge);
      for (dim = 0; dim < Rank; dim++)
        GridCenter[dim] = 0.5 * (LeftEdge[dim] + RightEdge[dim]);

      // Look for parents in level-1
      for (PArray = LevelArray[level - 1]; PArray; PArray = PArray->NextGridThisLevel) {
        Parent = PArray->GridHierarchyEntry;
        Parent->GridData->ReturnGridInfo(&Rank, TempDims, LeftParent, RightParent);

        // Grid won't necessarily be fully contained in initial
        // "parent".  Here we just look for overlap if the partitioned
        // grids weren't created to be fully contained within a
        // partition of the level-1 grid.

        match = true;
        for (dim = 0; dim < Rank; dim++)
          match &= (GridCenter[dim] >= LeftParent[dim]) && (GridCenter[dim] <= RightParent[dim]);

        if (match) {
          Current->ParentGrid = Parent;
          Current->NextGridThisLevel = Parent->NextGridNextLevel;
          Parent->NextGridNextLevel = Current;
          break;
        }  // ENDIF match

      }  // ENDFOR parent level grids
    }  // ENDFOR current level grids
  }  // ENDFOR level

  return SUCCESS;
}

void NestedRecursivelySetParticleCount(HierarchyEntry *GridPoint, PINT *Count) {
  // Add Count to the particle id's on this grid (which start from zero
  // since we are doing a parallel root grid i/o)

  GridPoint->GridData->AddToParticleNumber(Count);

  // Recursively apply this to siblings and children

  if (GridPoint->NextGridThisLevel != NULL)
    NestedRecursivelySetParticleCount(GridPoint->NextGridThisLevel, Count);

  if (GridPoint->NextGridNextLevel != NULL)

    NestedRecursivelySetParticleCount(GridPoint->NextGridNextLevel, Count);

  CommunicationBroadcastValue(Count, ROOT_PROCESSOR);
  return;
}
