/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE RAD-HYDRO IONIZATION TEST) 
/
/  written by: Daniel Reynolds
/  date:       July 2007
/
/  PURPOSE: 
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
#include "phys_constants.h"

// function prototypes
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

Eint grid::RHIonizationTestInitializeGrid(Eint NumChemicals, Real DensityConstant, Real VxConstant,
                                          Real VyConstant, Real VzConstant, Real IEConstant,
                                          Real EgConstant, Real HydrogenMassFraction,
                                          Real InitialFractionHII, Real InitialFractionHeII,
                                          Real InitialFractionHeIII, Eint local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RHIonizationTestInitializeGrid routine\n");

  // determine whether data should be allocated/initialized or not
  Eint NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // if grids allocated and already set up (i.e. restart), return
  if ((NumberOfBaryonFields > 5) && (BaryonField[5] != NULL))
    return SUCCESS;

  // create necessary baryon fields
  Eint RhoNum = 0, TENum = 0, IENum = 0, V0Num = 0, V1Num = 0, V2Num = 0, EgNum = 0, DeNum = 0,
       HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, kphHINum = 0, kphHeINum = 0,
       kphHeIINum = 0, gammaNum = 0, kdissH2INum = 0;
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
  if ((NumChemicals == 3) || (MultiSpecies > 0)) {
    FieldType[HeINum = NumberOfBaryonFields++] = HeIDensity;
    FieldType[HeIINum = NumberOfBaryonFields++] = HeIIDensity;
    FieldType[HeIIINum = NumberOfBaryonFields++] = HeIIIDensity;
  }
  // if using external chemistry/cooling, set rate fields
  if (RadiativeCooling) {
    FieldType[kphHINum = NumberOfBaryonFields++] = kphHI;
    FieldType[gammaNum = NumberOfBaryonFields++] = PhotoGamma;
    if (RadiativeTransferHydrogenOnly == FALSE) {
      FieldType[kphHeINum = NumberOfBaryonFields++] = kphHeI;
      FieldType[kphHeIINum = NumberOfBaryonFields++] = kphHeII;
    }
    if (MultiSpecies > 1)
      FieldType[kdissH2INum = NumberOfBaryonFields++] = kdissH2I;
  }

  // set the subgrid static flag (necessary??)
  //  SubgridsAreStatic = FALSE;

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
  if (debug1 && NewData) {
    enzo::print(stdout, "  Internal Unit Conversion Factors:\n");
    enzo::print(stdout, "         length = {:g}\n", LengthUnits);
    enzo::print(stdout, "           mass = {:g}\n", MassUnits);
    enzo::print(stdout, "           time = {:g}\n", TimeUnits);
  }

  // compute size of fields
  Eint dim, i;
  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // allocate fields
  if (NewData == TRUE) {
    this->AllocateGrids();
    for (i = 0; i < size; i++)
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;

    // set fluid density, total energy, [internal energy,] velocities,
    // radiation energy, electron density, chemical species
    Real TEConstant = (IEConstant + 0.5 * (VxConstant * VxConstant + VyConstant * VyConstant +
                                           VzConstant * VzConstant));
    Real HIIConstant = InitialFractionHII * HydrogenMassFraction * DensityConstant;
    Real HIConstant = HydrogenMassFraction * DensityConstant - HIIConstant;
    Real HeIIConstant = InitialFractionHeII * DensityConstant * (1.0 - HydrogenMassFraction);
    Real HeIIIConstant = InitialFractionHeIII * DensityConstant * (1.0 - HydrogenMassFraction);
    Real HeIConstant =
        (1.0 - HydrogenMassFraction) * DensityConstant - HeIIConstant - HeIIIConstant;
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
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        BaryonField[HeINum][i] = HeIConstant / DensityUnits;
        BaryonField[HeIINum][i] = HeIIConstant / DensityUnits;
        BaryonField[HeIIINum][i] = HeIIIConstant / DensityUnits;
      }
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[IENum][i] = IEConstant / eUnits;

    // if using external chemistry/cooling, set rate fields
    if (RadiativeCooling) {
      for (i = 0; i < size; i++)
        BaryonField[kphHINum][i] = 0.0;
      for (i = 0; i < size; i++)
        BaryonField[gammaNum][i] = 0.0;
      if (RadiativeTransferHydrogenOnly == FALSE) {
        for (i = 0; i < size; i++)
          BaryonField[kphHeINum][i] = 0.0;
        for (i = 0; i < size; i++)
          BaryonField[kphHeIINum][i] = 0.0;
      }
      if (MultiSpecies > 1)
        for (i = 0; i < size; i++)
          BaryonField[kdissH2INum][i] = 0.0;
    }

    // output some information on the test problem
    if (debug) {
      enzo::print(stdout, "\n  Initializing constant fields using CGS values:\n");
      enzo::print(stdout, "        density = {:g}\n", DensityConstant);
      enzo::print(stdout, "   total energy = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant);
      enzo::print(stdout, "     x-velocity = {:g}\n", VxConstant);
      enzo::print(stdout, "     y-velocity = {:g}\n", VyConstant);
      enzo::print(stdout, "     z-velocity = {:g}\n", VzConstant);
      enzo::print(stdout, "      radiation = {:g}\n", EgConstant);
      if (NumChemicals > 0) {
        enzo::print(stdout, "      electrons = {:g}\n", DeConstant);
        enzo::print(stdout, "            nHI = {:g}\n", HIConstant);
        enzo::print(stdout, "           nHII = {:g}\n", HIIConstant);
      }
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print(stdout, "           nHeI = {:g}\n", HeIConstant);
        enzo::print(stdout, "          nHeII = {:g}\n", HeIIConstant);
        enzo::print(stdout, "         nHeIII = {:g}\n", HeIIIConstant);
      }

      enzo::print(stdout, "\n  Corresponding Enzo internal values:\n");
      enzo::print(stdout, "        density = {:g}\n", BaryonField[RhoNum][1]);
      enzo::print(stdout, "   total energy = {:g}\n", BaryonField[TENum][1]);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", BaryonField[IENum][1]);
      enzo::print(stdout, "     x-velocity = {:g}\n", BaryonField[V0Num][1]);
      enzo::print(stdout, "     y-velocity = {:g}\n", BaryonField[V1Num][1]);
      enzo::print(stdout, "     z-velocity = {:g}\n", BaryonField[V2Num][1]);
      enzo::print(stdout, "      radiation = {:g}\n", BaryonField[EgNum][1]);
      if (NumChemicals > 0) {
        enzo::print(stdout, "      electrons = {:g}\n", BaryonField[DeNum][1]);
        enzo::print(stdout, "            nHI = {:g}\n", BaryonField[HINum][1]);
        enzo::print(stdout, "           nHII = {:g}\n", BaryonField[HIINum][1]);
      }
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print(stdout, "           nHeI = {:g}\n", BaryonField[HeINum][1]);
        enzo::print(stdout, "          nHeII = {:g}\n", BaryonField[HeIINum][1]);
        enzo::print(stdout, "         nHeIII = {:g}\n", BaryonField[HeIIINum][1]);
      }
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
