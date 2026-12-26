/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE PROTOSTELLAR CORE COLLAPSE TEST) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, June 2005.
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

#define DEFAULT_MU 0.6  // mean molecular mass for temperature field

// Initializes the 1D radiation free-streaming test along axis RadStreamDim
// (0=x, 1=y, or 2=z) and direction RadStreamDir (0=positive, 1=negative).
//
// Physics & Units: Converts uniform CGS density and radiation energy to code
// units via GetUnits, initializes gas internal energy from radiative
// equilibrium (T_r = (0.25 * c * E_g / sigma_SB)^(1/4)), and sets incoming
// ghost zones on the streaming domain boundary to Eg = 1.0 in code units.
//
// Algorithm:
//   Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
//   Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
//   Step 3: Initialize uniform static fluid and radiation background fields.
//   Step 4: Set unit radiation energy in inflow boundary ghost zones along
//           (RadStreamDim, RadStreamDir).
//
// Preconditions: Requires TRANSFER enabled; executes on CPU on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber).
int grid::RadHydroStreamTestInitializeGrid(Real DensityConstant, Real EgConstant, int RadStreamDim,
                                           int RadStreamDir, int local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RadHydroStreamTestInitializeGrid routine\n");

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
  double MassUnits = 1;
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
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
    //     printf("\n  P%" ISYM": Allocating %" ISYM" baryon fields of size %" ISYM" (%" ISYM"x%" ISYM"x%" ISYM")\n",
    // 	   MyProcessorNumber, NumberOfBaryonFields, size,
    // 	   GridDimension[0], GridDimension[1], GridDimension[2]);

    this->AllocateGrids();

    // Step 3: Initialize uniform static fluid and radiation background fields.
    int i, j, k;
    Real StBz = 5.6704e-5;
    Real IEConstant =
        1.0 / (Gamma - 1.0) / DEFAULT_MU * sqrt(sqrt((0.25 * clight * EgConstant / StBz)));
    Real TEConstant = IEConstant;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;
    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = 0.0;
      BaryonField[V1Num][i] = 0.0;
      BaryonField[V2Num][i] = 0.0;
      BaryonField[EgNum][i] = EgConstant / EUnits;
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // Log CGS and code-scaled streaming background values.
    if (debug) {
      enzo::print("RadHydroStreamTestInitializeGrid:\n");
      enzo::print("       RadStreamDim = {}\n", RadStreamDim);
      enzo::print("       RadStreamDir = {}\n", RadStreamDir);
      enzo::print("     MaxRadiationDt = {:g}\n", MaxRadiationDt);

      enzo::print("    DensityConstant = {:g}\n", DensityConstant);
      enzo::print("         TEConstant = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant);
      enzo::print("         EgConstant = {:g}\n", EgConstant);

      enzo::print("Corresponding scaled values:\n");
      enzo::print("    Density = {:g}\n", DensityConstant / DensityUnits);
      enzo::print("         TE = {:g}\n", TEConstant / eUnits);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant / eUnits);
      enzo::print("         Eg = {:g}\n", EgConstant / EUnits);
    }

    // Step 4: Set unit radiation energy in inflow boundary ghost zones along RadStreamDim.
    int idx;
    if (RadStreamDim == 0) {
      if (RadStreamDir == 0) {
        if (GridLeftEdge[0] == DomainLeftEdge[0]) {
          for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
            for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
              for (i = 0; i < GridStartIndex[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else if (RadStreamDir == 1) {
        if (GridRightEdge[0] == DomainRightEdge[0]) {
          for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
            for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
              for (i = GridEndIndex[0] + 1; i < GridDimension[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else {
        enzo::print(stderr, "RHStreamTest Error: illegal direction = {}\n", RadStreamDir);
        return FAIL;
      }
      // Handle y-axis streaming inflow on left (dir=0) or right (dir=1) domain boundary.
    } else if (RadStreamDim == 1) {
      if (RadStreamDir == 0) {
        if (GridLeftEdge[1] == DomainLeftEdge[1]) {
          for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
            for (j = 0; j < GridStartIndex[1]; j++)
              for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else if (RadStreamDir == 1) {
        if (GridRightEdge[1] == DomainRightEdge[1]) {
          for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
            for (j = GridEndIndex[1] + 1; j < GridDimension[1]; j++)
              for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else {
        enzo::print(stderr, "RHStreamTest Error: illegal direction = {}\n", RadStreamDir);
        return FAIL;
      }
      // Handle z-axis streaming inflow on left (dir=0) or right (dir=1) domain boundary.
    } else if (RadStreamDim == 2) {
      if (RadStreamDir == 0) {
        if (GridLeftEdge[2] == DomainLeftEdge[2]) {
          for (k = 0; k < GridStartIndex[2]; k++)
            for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
              for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else if (RadStreamDir == 1) {
        if (GridRightEdge[2] == DomainRightEdge[2]) {
          for (k = GridEndIndex[2] + 1; k < GridDimension[2]; k++)
            for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
              for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
                idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
                BaryonField[EgNum][idx] = 1.0;
              }
        }
      } else {
        enzo::print(stderr, "RHStreamTest Error: illegal direction = {}\n", RadStreamDir);
        return FAIL;
      }
    } else {
      enzo::print(stderr, "RHStreamTest Error: illegal dimension = {}\n", RadStreamDim);
      return FAIL;
    }
  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
