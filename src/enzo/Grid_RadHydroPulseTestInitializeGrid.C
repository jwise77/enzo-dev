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

// Initializes the radiative-hydrodynamic Gaussian radiation pulse diffusion
// test along axis RadPulseDim (0=x, 1=y, or 2=z).
//
// Physics & Units: Computes radiative-equilibrium gas energy from radiation
// temperature T_r = (E_g / a)^(1/4) (using RadCon = 4 * sigma_SB / c) and
// mean molecular weight DEFAULT_MU, then imprints a Gaussian pulse of
// amplitude EgAmp and width Fwhm centered on the grid along RadPulseDim.
//
// Algorithm:
//   Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
//   Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
//   Step 3: Initialize uniform static density, zero velocity, and background energy.
//   Step 4: Optionally log background CGS and code-scaled equilibrium values.
//   Step 5: Imprint the Gaussian radiation pulse and equilibrium total energy
//           across active interior zones along RadPulseDim.
//
// Preconditions: Requires TRANSFER enabled; executes on CPU on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber).
int grid::RadHydroPulseTestInitializeGrid(Real DensityConstant, Real EgConstant, int RadPulseDim,
                                          int local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RadHydroConstTestInitializeGrid routine\n");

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

    // Step 3: Initialize uniform static density, zero velocity, and background energy.
    int i, j, k;

    Real StBz = 5.6704e-5;
    Real RadCon = 4.0 * StBz / clight;

    Real IEConstant = 1.0 / (Gamma - 1.0) / DEFAULT_MU * sqrt(sqrt((EgConstant / RadCon)));
    Real TEConstant = IEConstant;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;

    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = 0.0;
      BaryonField[V1Num][i] = 0.0;
      BaryonField[V2Num][i] = 0.0;
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // Step 4: Log background CGS and code-scaled equilibrium values.
    if (debug) {
      enzo::print(stdout, "RadHydroPulseTestInitializeGrid:\n");
      enzo::print("        RadPulseDim = {}\n", RadPulseDim);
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

    // Configure Gaussian radiation pulse geometry centered along RadPulseDim.
    int idx;
    Real XCoord, YCoord, ZCoord, Arg, Center;
    Real EgAmp, EgVar, Fwhm;
    Real dX, dY, dZ;

    EgAmp = 1.0;
    Fwhm = 10.0;

    if (RadPulseDim == 0)
      Center = 0.5 * (GridRightEdge[0] - GridLeftEdge[0]);
    if (RadPulseDim == 1)
      Center = 0.5 * (GridRightEdge[1] - GridLeftEdge[1]);
    if (RadPulseDim == 2)
      Center = 0.5 * (GridRightEdge[2] - GridLeftEdge[2]);

    dX = *CellWidth[0];
    dY = *CellWidth[1];
    dZ = *CellWidth[2];

    // Step 5: Imprint Gaussian radiation pulse and equilibrium total energy along RadPulseDim.
    if (RadPulseDim == 0) {
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
            XCoord = GridLeftEdge[0] + (0.5 + Real(i - GridStartIndex[0])) * dX;
            Arg = (XCoord - Center) / Fwhm;
            EgVar = EgConstant + EgAmp * exp(-Arg * Arg);
            BaryonField[EgNum][idx] = EgVar;
            BaryonField[TENum][idx] =
                DensityConstant / (Gamma - 1.0) / DEFAULT_MU * sqrt(sqrt(EgVar / RadCon));
          }
      // Apply y-aligned Gaussian radiation pulse across active interior cells.
    } else if (RadPulseDim == 1) {
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
            idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
            YCoord = GridLeftEdge[1] + (0.5 + Real(j - GridStartIndex[1])) * dY;
            Arg = (YCoord - Center) / Fwhm;
            EgVar = EgConstant + EgAmp * exp(-Arg * Arg);
            BaryonField[EgNum][idx] = EgVar;
            BaryonField[TENum][idx] =
                DensityConstant / (Gamma - 1.0) / DEFAULT_MU * sqrt(sqrt(EgVar / RadCon));
          }
      // Apply z-aligned Gaussian radiation pulse across active interior cells.
    } else if (RadPulseDim == 2) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
          for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
            idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
            ZCoord = GridLeftEdge[2] + (0.5 + Real(k - GridStartIndex[2])) * dZ;
            Arg = (ZCoord - Center) / Fwhm;
            EgVar = EgConstant + EgAmp * exp(-Arg * Arg);
            BaryonField[EgNum][idx] = EgVar;
            BaryonField[TENum][idx] =
                DensityConstant / (Gamma - 1.0) / DEFAULT_MU * sqrt(sqrt(EgVar / RadCon));
          }
    } else {
      enzo::print(stderr, "RHPulseTest Error: illegal dimension = {}\n", RadPulseDim);
      return FAIL;
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
