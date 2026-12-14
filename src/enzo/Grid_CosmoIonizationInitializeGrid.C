/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A COLLAPSE TEST)
/
/  written by: Daniel Reynolds
/  date:       May 2008
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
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
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// function prototypes

Eint grid::CosmoIonizationInitializeGrid(Eint NumChemicals, Real VxConstant, Real VyConstant,
                                         Real VzConstant, Real IEConstant, Real EgConstant,
                                         Real HydrogenMassFraction, Real InitialFractionHII,
                                         Real InitialFractionHeII, Real InitialFractionHeIII,
                                         Real OmegaBaryonNow, Eint local) {
#ifdef TRANSFER
  //   if (MyProcessorNumber == ROOT_PROCESSOR)
  //     printf("Entering grid::CosmoIonizationInitializeGrid routine\n");

  // determine whether data should be allocated/initialized or not
  Eint NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // if grids allocated and already set up (i.e. restart), return
  if ((NumberOfBaryonFields > 5) && (BaryonField[5] != NULL))
    return SUCCESS;

  // create necessary baryon fields
  const enzo::init::FieldSchema schema = enzo::init::BuildRadHydroFLDFieldSchema(
      true, (NumChemicals == 3) || (MultiSpecies > 0), RadiativeCooling != 0, ImplicitProblem == 6,
      "GasEnergy");
  this->ApplyFieldSchema(schema);
  const Eint RhoNum = schema.find_or_zero(Density);
  const Eint TENum = schema.find_or_zero(TotalEnergy);
  const Eint GENum = schema.find_or_zero(InternalEnergy);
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
  SubgridsAreStatic = FALSE;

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
  if (debug && NewData) {
    enzo::print("  Internal Unit Conversion Factors:\n");
    enzo::print("         length = {:g}\n", LengthUnits);
    enzo::print("           mass = {:g}\n", MassUnits);
    enzo::print("           time = {:g}\n", TimeUnits);
  }

  // compute size of fields
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // allocate fields
  if (NewData == TRUE) {
    this->AllocateGrids();

    // set field data
    Eint i;
    Real TEConstant = (IEConstant + 0.5 * (VxConstant * VxConstant + VyConstant * VyConstant +
                                           VzConstant * VzConstant));
    Real rhoConstant = OmegaBaryonNow / OmegaMatterNow * DensityUnits;
    Real HIIConstant = rhoConstant * InitialFractionHII * HydrogenMassFraction;
    Real HIConstant = rhoConstant * HydrogenMassFraction - HIIConstant;
    Real HeIIConstant = rhoConstant * InitialFractionHeII * (1.0 - HydrogenMassFraction);
    Real HeIIIConstant = rhoConstant * InitialFractionHeIII * (1.0 - HydrogenMassFraction);
    Real HeIConstant = (1.0 - HydrogenMassFraction) * rhoConstant - HeIIConstant - HeIIIConstant;
    Real DeConstant = HIIConstant + 0.25 * HeIIConstant + 0.5 * HeIIIConstant;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;
    // initialize constant fields
    for (i = 0; i < size; i++) {
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = VxConstant / VelocityUnits;
      BaryonField[V1Num][i] = VyConstant / VelocityUnits;
      BaryonField[V2Num][i] = VzConstant / VelocityUnits;
      BaryonField[EgNum][i] = EgConstant / EUnits;
      BaryonField[RhoNum][i] = rhoConstant / DensityUnits;
      BaryonField[DeNum][i] = DeConstant / DensityUnits;
      BaryonField[HINum][i] = HIConstant / DensityUnits;
      BaryonField[HIINum][i] = HIIConstant / DensityUnits;
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        BaryonField[HeINum][i] = HeIConstant / DensityUnits;
        BaryonField[HeIINum][i] = HeIIConstant / DensityUnits;
        BaryonField[HeIIINum][i] = HeIIIConstant / DensityUnits;
      }
    }
    if (DualEnergyFormalism)
      for (i = 0; i < size; i++)
        BaryonField[GENum][i] = IEConstant / eUnits;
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

    if (debug && NewData) {
      enzo::print("\n  Initializing constant fields using CGS values:\n");
      enzo::print("        density = {:g}\n", rhoConstant);
      enzo::print("   total energy = {:g}\n", TEConstant);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant);
      enzo::print("     x-velocity = {:g}\n", VxConstant);
      enzo::print("     y-velocity = {:g}\n", VyConstant);
      enzo::print("     z-velocity = {:g}\n", VzConstant);
      enzo::print("      radiation = {:g}\n", EgConstant);
      enzo::print("      electrons = {:g}\n", DeConstant);
      enzo::print("            nHI = {:g}\n", HIConstant);
      enzo::print("           nHII = {:g}\n", HIIConstant);
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print("           nHeI = {:g}\n", HeIConstant);
        enzo::print("          nHeII = {:g}\n", HeIIConstant);
        enzo::print("         nHeIII = {:g}\n", HeIIIConstant);
      }

      enzo::print("Corresponding scaled values:\n");
      enzo::print("        density = {:g}\n", rhoConstant / DensityUnits);
      enzo::print("   total energy = {:g}\n", TEConstant / eUnits);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstant / eUnits);
      enzo::print("     x-velocity = {:g}\n", VxConstant / VelocityUnits);
      enzo::print("     y-velocity = {:g}\n", VyConstant / VelocityUnits);
      enzo::print("     z-velocity = {:g}\n", VzConstant / VelocityUnits);
      enzo::print("      radiation = {:g}\n", EgConstant / EUnits);
      enzo::print("      electrons = {:g}\n", DeConstant / DensityUnits);
      enzo::print("            nHI = {:g}\n", HIConstant / DensityUnits);
      enzo::print("           nHII = {:g}\n", HIIConstant / DensityUnits);
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print("           nHeI = {:g}\n", BaryonField[HeINum][1]);
        enzo::print("          nHeII = {:g}\n", BaryonField[HeIINum][1]);
        enzo::print("         nHeIII = {:g}\n", BaryonField[HeIIINum][1]);
      }
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
