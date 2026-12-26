/***********************************************************************
/
/  INITIALIZE FREE EXPANSION STAGE OF A BLAST WAVE
/
/  written by: John Wise
/  date:       August, 2009
/  modified1:  
/
/  PURPOSE:
/
/   REFERENCE: Draine & Woods, 1991, ApJ
/              Truelove & McKee, 1999, ApJS, 120, 299
/
/   Two dimensional parameters: explosion energy E and ambient density rho_1
/   Two independent variables: radius r, time t
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.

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
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// Initializes the Sedov / Truelove-McKee free-expansion blast-wave test problem
// (Draine & Woods 1991, ApJ; Truelove & McKee 1999, ApJS, 120, 299).
//
// Governing Physics & Units:
//   Sets MetaData.Time = 0 and computes ambient internal energy from
//   FreeExpansionTemperature / TemperatureUnits / ((Gamma - 1) * Mu), kinetic energy
//   0.5 * V^2, and optional MHD_RK magnetic energy 0.5 * B^2 / rho in code units.
//   Input FreeExpansionBField [Gauss] is scaled by sqrt(4 * pi * PressureUnits).
//
// Algorithm Steps:
//   Step 1: Parse FreeExpansion* ambient, explosion, and subgrid parameters from fptr.
//   Step 2: Compute code units, convert B-field, and set ambient gas/total energy.
//   Step 3: Set boundary conditions and initialize uniform ambient state on TopGrid.
//   Step 4: Build nested static subgrids (levels 1..MaximumRefinementLevel) and stamp blast.
//   Step 5: Project finest-grid solution up the hierarchy, register labels, log Outfptr.
//
// Residency & Invariants:
//   Runs identically on all MPI ranks (warnings and Outfptr output gated on root).
//   Subgrids are created only when MaximumRefinementLevel > 0 and NumberOfSubgridZones > 0.
int FreeExpansionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData) {
  /* parameter declarations */

  Real FreeExpansionTotalEnergy, FreeExpansionGasEnergy, B2, V2;
  FLOAT FreeExpansionSubgridLeft, FreeExpansionSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

  int FreeExpansionFullBox = FALSE;
  Real FreeExpansionVelocity[3] = {0.0, 0.0, 0.0};  // gas initally (t=0) at rest
  Real FreeExpansionBField[3] = {0.0, 0.0, 0.0};    // Gauss
  Real FreeExpansionDensity = 1.0;
  Real FreeExpansionMaxVelocity = FLOAT_UNDEFINED;  // km/s
  Real FreeExpansionRadius = 0.1;
  Real FreeExpansionMass = 1.0;         // Msun
  double FreeExpansionEnergy = 1e51;    // ergs
  Real FreeExpansionTemperature = 100;  // K

  // Step 1: Parse FreeExpansion* ambient, explosion, and subgrid parameters from fptr.
  // Use 3.5 zones on the finest level to resolve the initial explosion at t=0.
  FreeExpansionSubgridLeft = 0.0;
  FreeExpansionSubgridRight = 0.0;

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "FreeExpansionFullBox", FreeExpansionFullBox);
    ret += enzo::read_param(line, "FreeExpansionMass", FreeExpansionMass);
    ret += enzo::read_param(line, "FreeExpansionRadius", FreeExpansionRadius);
    ret += enzo::read_param(line, "FreeExpansionDensity", FreeExpansionDensity);
    ret += enzo::read_param(line, "FreeExpansionEnergy", FreeExpansionEnergy);
    ret += enzo::read_param(line, "FreeExpansionMaxVelocity", FreeExpansionMaxVelocity);
    ret += enzo::read_param(line, "FreeExpansionTemperature", FreeExpansionTemperature);
    ret += enzo::read_param_array(line, "FreeExpansionVelocity", FreeExpansionVelocity, 3);
    ret += enzo::read_param_array(line, "FreeExpansionBField", FreeExpansionBField, 3);
    ret += enzo::read_param(line, "FreeExpansionSubgridLeft", FreeExpansionSubgridLeft);
    ret += enzo::read_param(line, "FreeExpansionSubgridRight", FreeExpansionSubgridRight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "FreeExpansion") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Compute code units, convert B-field, and set ambient gas/total energy.

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits, PressureUnits,
      MagneticUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 0.0);

  PressureUnits = DensityUnits * (LengthUnits / TimeUnits) * (LengthUnits / TimeUnits);
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    FreeExpansionBField[dim] /= MagneticUnits;

  if (debug)
    enzo::print("Bunits = {:g} G, Bfield(code) = {:g} {:g} {:g}\n", MagneticUnits,
                FreeExpansionBField[0], FreeExpansionBField[1], FreeExpansionBField[2]);

  /* Set up current problem time, ambient total energy. */

  MetaData.Time = 0.0;
  FreeExpansionGasEnergy = FreeExpansionTemperature / TemperatureUnits / ((Gamma - 1.0) * Mu);

  V2 = 0;
  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    V2 += FreeExpansionVelocity[dim] * FreeExpansionVelocity[dim];
  FreeExpansionTotalEnergy = FreeExpansionGasEnergy + 0.5 * V2;

  if (HydroMethod == MHD_RK) {
    B2 = 0.0;
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      B2 += FreeExpansionBField[dim] * FreeExpansionBField[dim];
    FreeExpansionTotalEnergy += 0.5 * B2 / FreeExpansionDensity;
  }

  // Step 3: Set boundary conditions and initialize uniform ambient state on TopGrid.
  // Periodic boundaries apply when FullBox=1; otherwise keep reflecting defaults.

  if (FreeExpansionFullBox)
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      MetaData.LeftFaceBoundaryCondition[dim] = periodic;
      MetaData.RightFaceBoundaryCondition[dim] = periodic;
    }

  /* set up uniform grid as of before explosion */

  TopGrid.GridData->InitializeUniformGrid(FreeExpansionDensity, FreeExpansionTotalEnergy,
                                          FreeExpansionGasEnergy, FreeExpansionVelocity,
                                          FreeExpansionBField);

  // Step 4: Build nested static subgrids (levels 1..MaximumRefinementLevel) and stamp blast.

  HierarchyEntry **Subgrid;
  if (MaximumRefinementLevel > 0)
    Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

  /* Create new HierarchyEntries. */

  int lev;
  for (lev = 0; lev < MaximumRefinementLevel; lev++)
    Subgrid[lev] = new HierarchyEntry;

  for (lev = 0; lev < MaximumRefinementLevel; lev++) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      NumberOfSubgridZones[dim] =
          enzo::nint(
              (FreeExpansionSubgridRight - FreeExpansionSubgridLeft) /
              ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
          enzo::pow(RefineBy, lev + 1);

    if (debug)
      enzo::print("FreeExpansion:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                  NumberOfSubgridZones[0]);

    if (NumberOfSubgridZones[0] > 0) {
      /* fill them out */

      if (lev == 0)
        TopGrid.NextGridNextLevel = Subgrid[0];
      Subgrid[lev]->NextGridThisLevel = NULL;
      if (lev == MaximumRefinementLevel - 1)
        Subgrid[lev]->NextGridNextLevel = NULL;
      else
        Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];
      if (lev == 0)
        Subgrid[lev]->ParentGrid = &TopGrid;
      else
        Subgrid[lev]->ParentGrid = Subgrid[lev - 1];

      /* compute the dimensions and left/right edges for the subgrid */

      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
        LeftEdge[dim] = FreeExpansionSubgridLeft;
        RightEdge[dim] = FreeExpansionSubgridRight;
      }

      /* create a new subgrid and initialize it */

      Subgrid[lev]->GridData = new grid;
      Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
      Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge,
                                          0);
      Subgrid[lev]->GridData->InitializeUniformGrid(FreeExpansionDensity, FreeExpansionTotalEnergy,
                                                    FreeExpansionGasEnergy, FreeExpansionVelocity,
                                                    FreeExpansionBField);

      /* set up the initial explosion area on the finest resolution subgrid */

      if (lev == MaximumRefinementLevel - 1)
        Subgrid[lev]->GridData->FreeExpansionInitializeGrid(
            FreeExpansionFullBox, FreeExpansionDensity, FreeExpansionEnergy,
            FreeExpansionMaxVelocity, FreeExpansionMass, FreeExpansionRadius, DensityUnits,
            VelocityUnits, LengthUnits, TimeUnits);

    } else
      enzo::print("FreeExpansion: single grid start-up.\n");
  }  // ENDFOR levels

  // Step 5: Project finest-grid solution up the hierarchy, register labels, log Outfptr.

  for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)

    Subgrid[lev]->GridData->ProjectSolutionToParentGrid(*(Subgrid[lev - 1]->GridData));

  /* set up the root grid */

  if (MaximumRefinementLevel > 0)
    Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData));
  else
    TopGrid.GridData->FreeExpansionInitializeGrid(
        FreeExpansionFullBox, FreeExpansionDensity, FreeExpansionEnergy, FreeExpansionMaxVelocity,
        FreeExpansionMass, FreeExpansionRadius, DensityUnits, VelocityUnits, LengthUnits,
        TimeUnits);

  /* set up field names and units */
  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "FreeExpansionFullBox         = {}\n", FreeExpansionFullBox);
    enzo::print(Outfptr, "FreeExpansionDensity         = {:f}\n", FreeExpansionDensity);
    enzo::print(Outfptr, "FreeExpansionMass            = {:f}\n", FreeExpansionMass);
    enzo::print(Outfptr, "FreeExpansionRadius          = {:f}\n", FreeExpansionRadius);
    enzo::print(Outfptr, "FreeExpansionTemperature     = {:g}\n", FreeExpansionTemperature);
    enzo::print(Outfptr, "FreeExpansionEnergy          = {:g}\n", FreeExpansionEnergy);
    enzo::print(Outfptr, "FreeExpansionMaxVelocity     = {:f}\n", FreeExpansionMaxVelocity);
  }

  return SUCCESS;
}
