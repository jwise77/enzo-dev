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

// Initializes a spatially uniform radiative-hydrodynamic constant-state test
// with coupled FLD radiation energy and optional H/He chemical species.
//
// Physics & Units: Converts CGS mass density, specific internal energy, bulk
// velocity, and radiation energy density into dimensionless code units using
// GetUnits (eUnits = VelocityUnits^2, EUnits = DensityUnits * eUnits), and
// derives electron and ionic species densities from HMassFrac and initial
// ionization fractions.
//
// Algorithm:
//   Step 1: Check restart/ParallelRootGridIO flags and apply FLD field schema.
//   Step 2: Fetch CGS-to-code unit conversion factors on the owning MPI rank.
//   Step 3: Compute code-normalized states and fill all grid cells uniformly.
//   Step 4: Optionally log CGS and code-scaled initial values when debug is set.
//
// Preconditions: Requires TRANSFER enabled; executes on CPU on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber).
int grid::RadHydroConstTestInitializeGrid(int NumChemicals, Real DensityConstant, Real VxConstant,
                                          Real VyConstant, Real VzConstant, Real IEConstant,
                                          Real EgConstant, Real HMassFrac, Real InitFracHII,
                                          Real InitFracHeII, Real InitFracHeIII, int local) {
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
      enzo::init::BuildRadHydroFLDFieldSchema(NumChemicals > 0, NumChemicals == 3, false, false);
  this->ApplyFieldSchema(schema);
  const int RhoNum = schema.find_or_zero(Density);
  const int TENum = schema.find_or_zero(TotalEnergy);
  const int IENum = schema.find_or_zero(InternalEnergy);
  const int V0Num = schema.find_or_zero(Velocity1);
  const int V1Num = schema.find_or_zero(Velocity2);
  const int V2Num = schema.find_or_zero(Velocity3);
  const int EgNum = schema.find_or_zero(RadiationFreq0);
  const int DeNum = schema.find_or_zero(ElectronDensity);
  const int HINum = schema.find_or_zero(HIDensity);
  const int HIINum = schema.find_or_zero(HIIDensity);
  const int HeINum = schema.find_or_zero(HeIDensity);
  const int HeIINum = schema.find_or_zero(HeIIDensity);
  const int HeIIINum = schema.find_or_zero(HeIIIDensity);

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

    // Step 3: Compute CGS species densities and energy unit conversions.
    int i;
    Real TEConstant = IEConstant + 0.5 * (VxConstant * VxConstant + VyConstant * VyConstant +
                                          VzConstant * VzConstant);
    Real HIIConstant = InitFracHII * HMassFrac * DensityConstant;
    Real HIConstant = HMassFrac * DensityConstant - HIIConstant;
    Real HeIIConstant = InitFracHeII * DensityConstant * (1.0 - HMassFrac);
    Real HeIIIConstant = InitFracHeIII * DensityConstant * (1.0 - HMassFrac);
    Real HeIConstant = (1.0 - HMassFrac) * DensityConstant - HeIIConstant - HeIIIConstant;
    Real DeConstant = HIIConstant + 0.25 * HeIIConstant + 0.5 * HeIIIConstant;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;
    // Fill every grid cell with the uniform code-scaled fluid, radiation, and species fields.
    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = VxConstant / VelocityUnits;
      BaryonField[V1Num][i] = VyConstant / VelocityUnits;
      BaryonField[V2Num][i] = VzConstant / VelocityUnits;
      BaryonField[EgNum][i] = EgConstant / EUnits;
      if (NumChemicals > 0) {
        BaryonField[DeNum][i] = DeConstant / DensityUnits;
        BaryonField[HINum][i] = HIConstant / DensityUnits;
        BaryonField[HIINum][i] = HIIConstant / DensityUnits;
      }
      if (NumChemicals == 3) {
        BaryonField[HeINum][i] = HeIConstant / DensityUnits;
        BaryonField[HeIINum][i] = HeIIConstant / DensityUnits;
        BaryonField[HeIIINum][i] = HeIIIConstant / DensityUnits;
      }
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // Step 4: Log initial CGS and code-scaled hydrodynamic, radiation, and species values.
    if (debug) {
      enzo::print("\n  Initializing constant fields using CGS values:\n");
      enzo::print("        density = {:g}\n", DensityConstant);
      enzo::print("   total energy = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant);
      enzo::print("     x-velocity = {:g}\n", VxConstant);
      enzo::print("     y-velocity = {:g}\n", VyConstant);
      enzo::print("     z-velocity = {:g}\n", VzConstant);
      enzo::print("      radiation = {:g}\n", EgConstant);
      if (NumChemicals > 0) {
        enzo::print("      electrons = {:g}\n", DeConstant);
        enzo::print("            nHI = {:g}\n", HIConstant);
        enzo::print("           nHII = {:g}\n", HIIConstant);
      }
      if (NumChemicals == 3) {
        enzo::print("           nHeI = {:g}\n", HeIConstant);
        enzo::print("          nHeII = {:g}\n", HeIIConstant);
        enzo::print("         nHeIII = {:g}\n", HeIIIConstant);
      }

      // Print the corresponding dimensionless code-unit fields.
      enzo::print("Corresponding scaled values:\n");
      enzo::print("        density = {:g}\n", DensityConstant / DensityUnits);
      enzo::print("   total energy = {:g}\n", TEConstant / eUnits);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant / eUnits);
      enzo::print("     x-velocity = {:g}\n", VxConstant / VelocityUnits);
      enzo::print("     y-velocity = {:g}\n", VyConstant / VelocityUnits);
      enzo::print("     z-velocity = {:g}\n", VzConstant / VelocityUnits);
      enzo::print("      radiation = {:g}\n", EgConstant / EUnits);
      if (NumChemicals > 0) {
        enzo::print("      electrons = {:g}\n", DeConstant / DensityUnits);
        enzo::print("            nHI = {:g}\n", HIConstant / DensityUnits);
        enzo::print("           nHII = {:g}\n", HIIConstant / DensityUnits);
      }
      if (NumChemicals == 3) {
        enzo::print("           nHeI = {:g}\n", HeIConstant / DensityUnits);
        enzo::print("          nHeII = {:g}\n", HeIIConstant / DensityUnits);
        enzo::print("         nHeIII = {:g}\n", HeIIIConstant / DensityUnits);
      }
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
