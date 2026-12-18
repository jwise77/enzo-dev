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
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// function prototypes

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
  const enzo::init::FieldSchema schema = enzo::init::BuildRadHydroFLDFieldSchema(
      NumChemicals > 0, (NumChemicals == 3) || (MultiSpecies > 0), RadiativeCooling != 0, false);
  this->ApplyFieldSchema(schema);
  const Eint RhoNum = schema.find_or_zero(Density);
  const Eint TENum = schema.find_or_zero(TotalEnergy);
  const Eint IENum = schema.find_or_zero(InternalEnergy);
  const Eint V0Num = schema.find_or_zero(Velocity1);
  const Eint V1Num = schema.find_or_zero(Velocity2);
  const Eint V2Num = schema.find_or_zero(Velocity3);
  const Eint EgNum = schema.find_or_zero(RadiationFreq0);
  const Eint DeNum = schema.find_or_zero(ElectronDensity);
  const Eint HINum = schema.find_or_zero(HIDensity);
  const Eint HIINum = schema.find_or_zero(HIIDensity);
  const Eint HeINum = schema.find_or_zero(HeIDensity);
  const Eint HeIINum = schema.find_or_zero(HeIIDensity);
  const Eint HeIIINum = schema.find_or_zero(HeIIIDensity);
  const Eint kphHINum = schema.find_or_zero(kphHI);
  const Eint kphHeINum = schema.find_or_zero(kphHeI);
  const Eint kphHeIINum = schema.find_or_zero(kphHeII);
  const Eint gammaNum = schema.find_or_zero(PhotoGamma);
  const Eint kdissH2INum = schema.find_or_zero(kdissH2I);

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
