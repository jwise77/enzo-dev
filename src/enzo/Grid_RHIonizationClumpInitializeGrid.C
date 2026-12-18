/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE RAD-HYDRO CLUMP IONIZATION TEST) 
/
/  written by: Daniel Reynolds
/  date:       December 2007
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

Eint grid::RHIonizationClumpInitializeGrid(Eint NumChemicals, Real NumDensityIn, Real NumDensityOut,
                                           Real VxConst, Real VyConst, Real VzConst, Real IEConstIn,
                                           Real IEConstOut, Real EgConst, Real HMassFrac,
                                           Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                           Real ClumpCenterX, Real ClumpCenterY, Real ClumpCenterZ,
                                           Real ClumpRadius, Eint local) {
#ifdef TRANSFER
  //   if (debug)
  //     fprintf(stdout,"Entering grid::RHIonizationClumpInitializeGrid routine\n");

  // determine whether data should be allocated/initialized or not
  Eint NewData = TRUE;
  if ((ParallelRootGridIO == TRUE) && (local == 0))
    NewData = FALSE;

  // if grids allocated and already set up (i.e. restart), return
  if ((NumberOfBaryonFields > 5) && (BaryonField[5] != NULL))
    return SUCCESS;

  // create necessary baryon fields
  const enzo::init::FieldSchema schema = enzo::init::BuildRadHydroFLDFieldSchema(
      true, (NumChemicals == 3) || (MultiSpecies > 0), RadiativeCooling != 0, false);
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
    this->AllocateGrids();

    // set fluid density, total energy, [internal energy,] velocities,
    // radiation energy, electron density, chemical species
    Eint i, j, k;
    Real TEConstIn =
        (IEConstIn + 0.5 * (VxConst * VxConst + VyConst * VyConst + VzConst * VzConst));
    Real TEConstOut =
        (IEConstOut + 0.5 * (VxConst * VxConst + VyConst * VyConst + VzConst * VzConst));
    Real RhoConstIn = NumDensityIn * mh;
    Real RhoConstOut = NumDensityOut * mh;
    Real HIIConstIn = InitFracHII * HMassFrac * RhoConstIn;
    Real HIIConstOut = InitFracHII * HMassFrac * RhoConstOut;
    Real HIConstIn = HMassFrac * RhoConstIn - HIIConstIn;
    Real HIConstOut = HMassFrac * RhoConstOut - HIIConstOut;
    Real HeIIConstIn = InitFracHeII * (1.0 - HMassFrac) * RhoConstIn;
    Real HeIIConstOut = InitFracHeII * (1.0 - HMassFrac) * RhoConstOut;
    Real HeIIIConstIn = InitFracHeIII * (1.0 - HMassFrac) * RhoConstIn;
    Real HeIIIConstOut = InitFracHeIII * (1.0 - HMassFrac) * RhoConstOut;
    Real HeIConstIn = (1.0 - HMassFrac) * RhoConstIn - HeIIConstIn - HeIIIConstIn;
    Real HeIConstOut = (1.0 - HMassFrac) * RhoConstOut - HeIIConstOut - HeIIIConstOut;
    Real DeConstIn = HIIConstIn + 0.25 * HeIIConstIn + 0.5 * HeIIIConstIn;
    Real DeConstOut = HIIConstOut + 0.25 * HeIIConstOut + 0.5 * HeIIIConstOut;
    Real eUnits = VelocityUnits * VelocityUnits;
    Real EUnits = DensityUnits * eUnits;
    // initialize clump-independent quantities
    for (i = 0; i < size; i++) {
      BaryonField[V0Num][i] = VxConst / VelocityUnits;
      BaryonField[V1Num][i] = VyConst / VelocityUnits;
      BaryonField[V2Num][i] = VzConst / VelocityUnits;
      BaryonField[EgNum][i] = EgConst / EUnits;
    }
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

    // initialize clump-dependent quantities
    Real TotDens = 0.0;
    Real gridx0l = GridLeftEdge[0];
    Real gridx0r = GridRightEdge[0];
    Real gridx1l = GridLeftEdge[1];
    Real gridx1r = GridRightEdge[1];
    Real gridx2l = GridLeftEdge[2];
    Real gridx2r = GridRightEdge[2];
    Real dx0 = (gridx0r - gridx0l) / (GridEndIndex[0] - GridStartIndex[0] + 1);
    Real dx1 = (gridx1r - gridx1l) / (GridEndIndex[1] - GridStartIndex[1] + 1);
    Real dx2 = (gridx2r - gridx2l) / (GridEndIndex[2] - GridStartIndex[2] + 1);
    Eint idx, l;
    Real x0l, x0r, x1l, x1r, x2l, x2r, Vin, Vout;
    Real d[8];
    for (k = 0; k < GridDimension[2]; k++) {
      x2l = gridx2l + (k - GridStartIndex[2]) * dx2 - ClumpCenterZ;
      x2r = x2l + dx2;
      for (j = 0; j < GridDimension[1]; j++) {
        x1l = gridx1l + (j - GridStartIndex[1]) * dx1 - ClumpCenterY;
        x1r = x1l + dx1;
        for (i = 0; i < GridDimension[0]; i++) {
          idx = (k * GridDimension[1] + j) * GridDimension[0] + i;
          x0l = gridx0l + (i - GridStartIndex[0]) * dx0 - ClumpCenterX;
          x0r = x0l + dx0;
          d[0] = sqrt(x0l * x0l + x1l * x1l + x2l * x2l);
          d[1] = sqrt(x0r * x0r + x1l * x1l + x2l * x2l);
          d[2] = sqrt(x0l * x0l + x1r * x1r + x2l * x2l);
          d[3] = sqrt(x0r * x0r + x1r * x1r + x2l * x2l);
          d[4] = sqrt(x0l * x0l + x1l * x1l + x2r * x2r);
          d[5] = sqrt(x0r * x0r + x1l * x1l + x2r * x2r);
          d[6] = sqrt(x0l * x0l + x1r * x1r + x2r * x2r);
          d[7] = sqrt(x0r * x0r + x1r * x1r + x2r * x2r);

          // approximate volume of cell inside/outside clump
          Vin = 0.0;
          for (l = 0; l < 8; l++)
            Vin += (d[l] <= ClumpRadius) ? 0.125 : 0.0;
          Vout = 1.0 - Vin;

          // set remaining quantities based on approx. volume in/out of clump
          BaryonField[RhoNum][idx] = (Vout * RhoConstOut + Vin * RhoConstIn) / DensityUnits;
          TotDens += BaryonField[RhoNum][idx];
          BaryonField[TENum][idx] = (Vout * TEConstOut + Vin * TEConstIn) / eUnits;
          if (DualEnergyFormalism)
            BaryonField[IENum][idx] = (Vout * IEConstOut + Vin * IEConstIn) / eUnits;
          BaryonField[DeNum][idx] = (Vout * DeConstOut + Vin * DeConstIn) / DensityUnits;
          BaryonField[HINum][idx] = (Vout * HIConstOut + Vin * HIConstIn) / DensityUnits;
          BaryonField[HIINum][idx] = (Vout * HIIConstOut + Vin * HIIConstIn) / DensityUnits;
          if ((NumChemicals == 3) || (MultiSpecies > 0)) {
            BaryonField[HeINum][idx] = (Vout * HeIConstOut + Vin * HeIConstIn) / DensityUnits;
            BaryonField[HeIINum][idx] = (Vout * HeIIConstOut + Vin * HeIIConstIn) / DensityUnits;
            BaryonField[HeIIINum][idx] = (Vout * HeIIIConstOut + Vin * HeIIIConstIn) / DensityUnits;
          }
        }
      }
    }

    // output debugging values to stdout
    if (debug) {
      enzo::print("\n  Initializing constant fields using CGS values:\n");
      enzo::print("  Total overall density = {:g}\n", TotDens);
      enzo::print("  Grid bounds = [{:g},{:g}]x[{:g},{:g}]x[{:g},{:g}]\n", gridx0l, gridx0r,
                  gridx1l, gridx1r, gridx2l, gridx2r);
      enzo::print("  Grid dims = {}x{}x{}\n", (GridEndIndex[0] - GridStartIndex[0] + 1),
                  (GridEndIndex[1] - GridStartIndex[1] + 1),
                  (GridEndIndex[2] - GridStartIndex[2] + 1));
      enzo::print("  dx, dy, dz = {:g}, {:g}, {:g}\n", dx0, dx1, dx2);
      enzo::print("  ClumpCenter = {:g}, {:g}, {:g}\n", ClumpCenterX, ClumpCenterY, ClumpCenterZ);
      enzo::print("  ClumpRadius = {:g}\n", ClumpRadius);

      enzo::print("  Outside the clump:\n");
      enzo::print("        density = {:g}\n", RhoConstOut);
      enzo::print("   total energy = {:g}\n", TEConstOut);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstOut);
      enzo::print("     x-velocity = {:g}\n", VxConst);
      enzo::print("     y-velocity = {:g}\n", VyConst);
      enzo::print("     z-velocity = {:g}\n", VzConst);
      enzo::print("      radiation = {:g}\n", EgConst);
      enzo::print("      electrons = {:g}\n", DeConstOut);
      enzo::print("            nHI = {:g}\n", HIConstOut);
      enzo::print("           nHII = {:g}\n", HIIConstOut);
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print("           nHeI = {:g}\n", HeIConstOut);
        enzo::print("          nHeII = {:g}\n", HeIIConstOut);
        enzo::print("         nHeIII = {:g}\n", HeIIIConstOut);
      }

      enzo::print("\n  Inside the clump:\n");
      enzo::print("        density = {:g}\n", RhoConstIn);
      enzo::print("   total energy = {:g}\n", TEConstIn);
      if (DualEnergyFormalism)
        enzo::print("   internal energy = {:g}\n", IEConstIn);
      enzo::print("     x-velocity = {:g}\n", VxConst);
      enzo::print("     y-velocity = {:g}\n", VyConst);
      enzo::print("     z-velocity = {:g}\n", VzConst);
      enzo::print("      radiation = {:g}\n", EgConst);
      enzo::print("      electrons = {:g}\n", DeConstIn);
      enzo::print("            nHI = {:g}\n", HIConstIn);
      enzo::print("           nHII = {:g}\n", HIIConstIn);
      if ((NumChemicals == 3) || (MultiSpecies > 0)) {
        enzo::print("           nHeI = {:g}\n", HeIConstIn);
        enzo::print("          nHeII = {:g}\n", HeIIConstIn);
        enzo::print("         nHeIII = {:g}\n", HeIIIConstIn);
      }
    }

  }  // end if NewData == TRUE

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
