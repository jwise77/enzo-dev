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
#include "phys_constants.h"

// function prototypes
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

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
  Eint RhoNum = 0, TENum = 0, GENum = 0, V0Num = 0, V1Num = 0, V2Num = 0, EgNum = 0, DeNum = 0,
       HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, kphHINum = 0, kphHeINum = 0,
       kphHeIINum = 0, gammaNum = 0, kdissH2INum = 0, etaNum = 0;
  NumberOfBaryonFields = 0;
  FieldType[RhoNum = NumberOfBaryonFields++] = Density;
  FieldType[TENum = NumberOfBaryonFields++] = TotalEnergy;
  if (DualEnergyFormalism)
    FieldType[GENum = NumberOfBaryonFields++] = InternalEnergy;
  FieldType[V0Num = NumberOfBaryonFields++] = Velocity1;
  FieldType[V1Num = NumberOfBaryonFields++] = Velocity2;
  FieldType[V2Num = NumberOfBaryonFields++] = Velocity3;
  FieldType[EgNum = NumberOfBaryonFields++] = RadiationFreq0;
  FieldType[DeNum = NumberOfBaryonFields++] = ElectronDensity;
  FieldType[HINum = NumberOfBaryonFields++] = HIDensity;
  FieldType[HIINum = NumberOfBaryonFields++] = HIIDensity;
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
  // if using the AMRFLDSplit solver, set a field for the emissivity
  if (ImplicitProblem == 6)
    FieldType[etaNum = NumberOfBaryonFields++] = Emissivity0;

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
