/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE PROTOSTELLAR CORE COLLAPSE TEST) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  John Hayes, June 2007; cloned for the Grey Marshak wave problem.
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
#include "phys_constants.h"

// Initializes the grey radiative-transfer Marshak wave test with static gas
// and an incident radiation energy boundary condition along GreyMarshDir.
//
// Physics & Units: Converts uniform CGS gas density, specific internal energy,
// and background radiation energy density into code units via GetUnits, then
// sets left-edge ghost cells along GreyMarshDir to EgConstant / EUnits when
// the grid abuts DomainLeftEdge[GreyMarshDir].
//
// Algorithm:
//   Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
//   Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
//   Step 3: Initialize uniform static fluid and radiation background fields.
//   Step 4: Set incident radiation energy in left-domain boundary ghost cells.
//
// Preconditions: Requires TRANSFER enabled; executes on CPU on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber).
int grid::RadHydroGreyMarshakWaveInitializeGrid(Real DensityConstant, Real IEConstant,
                                                Real EgConstant, int GreyMarshDir, int local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RadHydroGreyMarshakWaveInitializeGrid routine\n");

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

    // Step 3: Initialize uniform static fluid and radiation background fields.

    int i, j, k;

    Real Vxconstant = 0.0;
    Real Vyconstant = 0.0;
    Real Vzconstant = 0.0;
    Real TEConstant = IEConstant + 0.5 * (Vxconstant * Vxconstant + Vyconstant * Vyconstant +
                                          Vzconstant * Vzconstant);
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;

    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = Vxconstant / VelocityUnits;
      BaryonField[V1Num][i] = Vyconstant / VelocityUnits;
      BaryonField[V2Num][i] = Vzconstant / VelocityUnits;
      BaryonField[EgNum][i] = EgConstant / EUnits;
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // Log CGS and code-scaled initial fluid and radiation states.
    if (debug) {
      enzo::print("RadHydroStreamTestInitializeGrid:\n");
      enzo::print("       GreyMarshDir = {}\n", GreyMarshDir);
      enzo::print("     MaxRadiationDt = {:g}\n", MaxRadiationDt);

      enzo::print("    DensityConstant = {:g}\n", DensityConstant);
      enzo::print("         TEConstant = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("         IEConstant = {:g}\n", IEConstant);
      enzo::print("         EgConstant = {:g}\n", EgConstant);

      enzo::print("Corresponding scaled values:\n");
      enzo::print("    Density = {:g}\n", DensityConstant / DensityUnits);
      enzo::print("         TE = {:g}\n", TEConstant / eUnits);
      if (DualEnergyFormalism)
        enzo::print("         IE = {:g}\n", IEConstant / eUnits);
      enzo::print("         Eg = {:g}\n", EgConstant / EUnits);
    }

    // Step 4: Set incident radiation energy in left-edge ghost cells along GreyMarshDir.
    if (GreyMarshDir == 0) {
      if (GridLeftEdge[0] == DomainLeftEdge[0])
        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = 0; i < GridStartIndex[0]; i++)
              BaryonField[EgNum][(k * GridDimension[1] + j) * GridDimension[0] + i] =
                  EgConstant / EUnits;
    } else if (GreyMarshDir == 1) {
      if (GridLeftEdge[1] == DomainLeftEdge[1])
        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = 0; j < GridStartIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              BaryonField[EgNum][(k * GridDimension[1] + j) * GridDimension[0] + i] =
                  EgConstant / EUnits;
    } else if (GreyMarshDir == 2) {
      if (GridLeftEdge[2] == DomainLeftEdge[2])
        for (k = 0; k < GridStartIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              BaryonField[EgNum][(k * GridDimension[1] + j) * GridDimension[0] + i] =
                  EgConstant / EUnits;
    } else {
      enzo::print(stderr, "GreyMarshakTest Error: illegal direction = {}\n", GreyMarshDir);
      return FAIL;
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
