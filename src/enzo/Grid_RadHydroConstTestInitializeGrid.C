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

// function prototypes
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

Eint grid::RadHydroConstTestInitializeGrid(Eint NumChemicals, Real DensityConstant, Real VxConstant,
                                           Real VyConstant, Real VzConstant, Real IEConstant,
                                           Real EgConstant, Real HMassFrac, Real InitFracHII,
                                           Real InitFracHeII, Real InitFracHeIII, Eint local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RadHydroConstTestInitializeGrid routine\n");

  // determine whether data should be allocated/initialized or not
  Eint NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // if grids allocated and already set up (i.e. restart), return
  if ((NumberOfBaryonFields > 5) && (BaryonField[5] != NULL))
    return SUCCESS;

  // create necessary baryon fields
  Eint RhoNum, TENum, IENum, V0Num, V1Num, V2Num, EgNum, DeNum, HINum, HIINum, HeINum, HeIINum,
      HeIIINum;
  NumberOfBaryonFields = 0;
  FieldType[RhoNum = NumberOfBaryonFields++] = Density;
  FieldType[TENum = NumberOfBaryonFields++] = TotalEnergy;
  if (DualEnergyFormalism)
    FieldType[IENum = NumberOfBaryonFields++] = InternalEnergy;
  FieldType[V0Num = NumberOfBaryonFields++] = Velocity1;
  FieldType[V1Num = NumberOfBaryonFields++] = Velocity2;
  FieldType[V2Num = NumberOfBaryonFields++] = Velocity3;
  FieldType[EgNum = NumberOfBaryonFields++] = RadiationFreq0;
  if (NumChemicals > 0) {
    FieldType[DeNum = NumberOfBaryonFields++] = ElectronDensity;
    FieldType[HINum = NumberOfBaryonFields++] = HIDensity;
    FieldType[HIINum = NumberOfBaryonFields++] = HIIDensity;
  }
  if (NumChemicals == 3) {
    FieldType[HeINum = NumberOfBaryonFields++] = HeIDensity;
    FieldType[HeIINum = NumberOfBaryonFields++] = HeIIDensity;
    FieldType[HeIIINum = NumberOfBaryonFields++] = HeIIIDensity;
  }

  // set the subgrid static flag (necessary??)
  SubgridsAreStatic = FALSE;  // no subgrids

  // Return if this doesn't concern us.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Get various units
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
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // allocate fields
  if (NewData == TRUE) {
    //     printf("\n  P%" ISYM": Allocating %" ISYM" baryon fields of size %" ISYM" (%" ISYM"x%" ISYM"x%" ISYM")\n",
    // 	   MyProcessorNumber, NumberOfBaryonFields, size,
    // 	   GridDimension[0], GridDimension[1], GridDimension[2]);

    this->AllocateGrids();

    // set fluid density, total energy, [internal energy,] velocities,
    // radiation energy, electron density, chemical species
    Eint i;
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
