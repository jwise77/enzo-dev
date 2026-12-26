/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE PROTOSTELLAR CORE COLLAPSE TEST) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  John Hayes, July 2007; cloned for the radiation shock problem.
/
/  PURPOSE: Sets the initial core region.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"

// Initializes a uniform inflow state for the radiative shock test along
// ShockDir (0=x, 1=y, or 2=z).
//
// Physics & Units: Converts CGS mass density, total specific energy, radiation
// energy density, and inflow velocity into code units via GetUnits, deriving
// internal energy as IEConstant = TEConstant - 0.5 * VelocityConstant^2.
//
// Algorithm:
//   Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
//   Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
//   Step 3: Populate uniform density, energy, radiation, and ShockDir-aligned velocity.
//   Step 4: Optionally log initial CGS and code-scaled shock parameters.
//
// Preconditions: Requires TRANSFER enabled; executes on CPU on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber).
int grid::RadHydroRadShockInitializeGrid(Real DensityConstant, Real TEConstant, Real REConstant,
                                         Real VelocityConstant, int ShockDir, int local) {
#ifdef TRANSFER
  //   if (MyProcessorNumber == ROOT_PROCESSOR)
  //     fprintf(stdout,"Entering grid::RadHydroRadShockInitializeGrid routine\n");

  // Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
  int NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // if grids allocated and already set up (i.e. restart), return
  if ((NumberOfBaryonFields > 5) && (BaryonField[5] != NULL))
    return SUCCESS;

  // create necessary baryon fields
  const enzo::init::FieldSchema schema =
      enzo::init::BuildRadHydroFLDFieldSchema(false, false, false, false);
  this->ApplyFieldSchema(schema);
  const int RhoNum = schema.find_or_zero(Density);
  const int TENum = schema.find_or_zero(TotalEnergy);
  const int IENum = schema.find_or_zero(InternalEnergy);
  const int V0Num = schema.find_or_zero(Velocity1);
  const int V1Num = schema.find_or_zero(Velocity2);
  const int V2Num = schema.find_or_zero(Velocity3);
  const int EgNum = schema.find_or_zero(RadiationFreq0);

  // set the subgrid static flag (necessary??)
  SubgridsAreStatic = FALSE;  // no subgrids

  // Return if this doesn't concern us.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }
  if (debug) {
    enzo::print(stdout, "  Internal Unit Conversion Factors:\n");
    enzo::print(stdout, "         length = {:g}\n", LengthUnits);
    enzo::print(stdout, "           mass = {:g}\n", MassUnits);
    enzo::print(stdout, "           time = {:g}\n", TimeUnits);
  }

  // compute size of fields
  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // allocate fields
  if (NewData == TRUE) {
    this->AllocateGrids();

    // Step 3: Populate uniform density, total energy, and radiation energy fields.
    int i;
    Real IEConstant = TEConstant - 0.5 * VelocityConstant * VelocityConstant;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;
    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[EgNum][i] = REConstant / EUnits;
    }

    // Align uniform inflow velocity with ShockDir and zero transverse components.
    if (ShockDir == 0)
      for (i = 0; i < size; i++) {
        BaryonField[V0Num][i] = VelocityConstant / VelocityUnits;
        BaryonField[V1Num][i] = 0.0;
        BaryonField[V2Num][i] = 0.0;
      }

    if (ShockDir == 1)
      for (i = 0; i < size; i++) {
        BaryonField[V0Num][i] = 0.0;
        BaryonField[V1Num][i] = VelocityConstant / VelocityUnits;
        BaryonField[V2Num][i] = 0.0;
      }

    if (ShockDir == 2)
      for (i = 0; i < size; i++) {
        BaryonField[V0Num][i] = 0.0;
        BaryonField[V1Num][i] = 0.0;
        BaryonField[V2Num][i] = VelocityConstant / VelocityUnits;
      }

    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // Step 4: Log initial CGS and code-scaled shock state parameters.
    if (debug) {
      enzo::print(stdout, "RadHydroRadShockInitializeGrid:\n");
      enzo::print("           ShockDir = {}\n", ShockDir);

      enzo::print("    DensityConstant = {:g}\n", DensityConstant);
      enzo::print("         TEConstant = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("         IEConstant = {:g}\n", IEConstant);
      enzo::print("         REConstant = {:g}\n", REConstant);

      enzo::print("Corresponding scaled values:\n");
      enzo::print("    Density = {:g}\n", DensityConstant / DensityUnits);
      enzo::print("         TE = {:g}\n", TEConstant / eUnits);
      if (DualEnergyFormalism)
        enzo::print("         IE = {:g}\n", IEConstant / eUnits);
      enzo::print("         RE = {:g}\n", REConstant / EUnits);
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
