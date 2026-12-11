/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE FREE-STREAMING RADIATION TEST) 
/
/  written by: Daniel Reynolds
/  date:       June 2009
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

Eint grid::FSMultiSourceInitializeGrid(Real DensityConstant, Real VxConstant, Real VyConstant,
                                       Real VzConstant, Real TEConstant, Real RadConstant,
                                       Eint local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::FSMultiSourceInitializeGrid routine\n");

  // determine whether data should be allocated/initialized or not
  Eint NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // create necessary baryon fields
  Eint RhoNum, TENum, V0Num, V1Num, V2Num, RadNum;
  NumberOfBaryonFields = 0;
  FieldType[RhoNum = NumberOfBaryonFields++] = Density;
  FieldType[TENum = NumberOfBaryonFields++] = TotalEnergy;
  FieldType[V0Num = NumberOfBaryonFields++] = Velocity1;
  FieldType[V1Num = NumberOfBaryonFields++] = Velocity2;
  FieldType[V2Num = NumberOfBaryonFields++] = Velocity3;
  FieldType[RadNum = NumberOfBaryonFields++] = RadiationFreq0;

  // set the subgrid static flag (necessary??)
  SubgridsAreStatic = FALSE;  // no subgrids

  // Return if this doesn't concern us.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Get various units
  double MassUnits = 1.0;
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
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

  // allocate fields
  if (NewData == TRUE) {
    // compute size of fields
    Eint size = 1;
    for (Eint dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    // allocate the fields
    this->AllocateGrids();

    // set fluid density, total energy, [internal energy,] velocities,
    // radiation energy, electron density, chemical species
    Eint i;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real rUnits = DensityUnits * eUnits;
    for (i = 0; i < size; i++) {
      BaryonField[RhoNum][i] = DensityConstant / DensityUnits;
      BaryonField[TENum][i] = TEConstant / eUnits;
      BaryonField[V0Num][i] = VxConstant / VelocityUnits;
      BaryonField[V1Num][i] = VyConstant / VelocityUnits;
      BaryonField[V2Num][i] = VzConstant / VelocityUnits;
      BaryonField[RadNum][i] = RadConstant / rUnits;
    }

    if (debug) {
      enzo::print("\n  Initializing constant fields using CGS values:\n");
      enzo::print("        density = {:g}\n", DensityConstant);
      enzo::print("   total energy = {:g}\n", TEConstant);
      enzo::print("     x-velocity = {:g}\n", VxConstant);
      enzo::print("     y-velocity = {:g}\n", VyConstant);
      enzo::print("     z-velocity = {:g}\n", VzConstant);
      enzo::print("      radiation = {:g}\n", RadConstant);

      enzo::print("Corresponding scaled values:\n");
      enzo::print("        density = {:g}\n", DensityConstant / DensityUnits);
      enzo::print("   total energy = {:g}\n", TEConstant / eUnits);
      enzo::print("     x-velocity = {:g}\n", VxConstant / VelocityUnits);
      enzo::print("     y-velocity = {:g}\n", VyConstant / VelocityUnits);
      enzo::print("     z-velocity = {:g}\n", VzConstant / VelocityUnits);
      enzo::print("      radiation = {:g}\n", RadConstant / rUnits);
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
