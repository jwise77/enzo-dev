////////////////////////////////////////////////////////////////////////////////
//
//  GRID CLASS
//
//  written by: Brian O'Shea
//  date:       March 2010
//  modified1:
//
//  PURPOSE: Initialize conduction bubble test problem.
//
//  RETURNS: FAIL or SUCCESS
//
////////////////////////////////////////////////////////////////////////////////

#include <stdio.h>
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

// Function prototypes
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

Eint FindField(Eint field, Eint farray[], Eint numfields);

// Grid Initializer: all input values are in Enzo internal units
Eint grid::StratifiedMediumExplosionInitialize(FLOAT BubbleRadius, Eint PulseType,
                                               Real ExplosionEnergy,
                                               FLOAT BubbleCenter[MAX_DIMENSION]) {
  if (debug) {
    enzo::print("Entering ConductionBubbleInitialize\n");
    fflush(stdout);
  }

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  FLOAT x, y, z, r2;

  Eint i, j, k;

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, MetalNum;

  Real TemperatureUnits = 1.0, DensityUnits = 1.0, LengthUnits = 1.0;
  Real VelocityUnits = 1.0, TimeUnits = 1.0;
  double MassUnits = 1.0;

  // Get system of units
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  FLOAT ScaleHeight = 8.0e+5;  // scale height in cm
  Real GroundTemp = 300.0;     // ground temperature in K
  Real GroundEnergy, GroundDensity;

  Real mu = 1.2;

  GroundEnergy = (kboltz * GroundTemp) / ((Gamma - 1.0) * mu * mh);
  GroundEnergy /= (VelocityUnits * VelocityUnits);

  GroundDensity = 1.2e-3 / DensityUnits;  // grams/cc in Enzo internal units
  ScaleHeight /= LengthUnits;             // scale height in enzo internal units

  // ExplosionEnergy comes in as kilotons
  // one kiloton = 4.184e12 Joules = 4.184e19 ergs
  ExplosionEnergy *= 4.184e19;  // now in ergs

  enzo::print("ExplosionEnergy is {:e} (pre-conversion)\n", ExplosionEnergy);

  // now in Enzo internal units
  ExplosionEnergy /= (double(DensityUnits) * enzo::pow(double(LengthUnits), 5.0) *
                      enzo::pow(double(TimeUnits), -2.0));

  enzo::print("ExplosionEnergy is {:e} (post-conversion)\n", ExplosionEnergy);

  Real Mass = 1.0;

  if (GridRank == 1) {
    Mass = GroundDensity * 2.0 * BubbleRadius;
  }

  if (GridRank == 2) {
    Mass = GroundDensity * pi * enzo::pow(BubbleRadius, 3.0);
  }

  if (GridRank == 3) {
    Mass = GroundDensity * 4.0 * pi / 3.0 * enzo::pow(BubbleRadius, 3.0);
  }

  // energy per mass
  ExplosionEnergy /= Mass;

  enzo::print("ExplosionEnergy is {:e} (mass is {:e}, bubble radius is {})\n", ExplosionEnergy,
              Mass, enzo::full_prec(BubbleRadius));

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  enzo::print("GroundEnergy is {:e} in code units (explosion energy is {:e})\n", GroundEnergy,
              ExplosionEnergy);

  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) == -1)
    MetalNum = 0;

  Eint GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  for (Eint dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = 0;
    GridEnd[dim] = GridDimension[dim] - 1;
  }

  FLOAT celldist;

  // loop over grid and set cell values: we're setting both the
  // pulse values and the background values here.
  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        /* Compute position of the cell and find distance 
	   from the center of the bubble */
        x = y = z = 0.0;

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        r2 = enzo::pow(x - BubbleCenter[0], 2.0);  // currently distance^2

        if (GridRank > 1) {
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          r2 += enzo::pow(y - BubbleCenter[1], 2.0);
        }

        if (GridRank > 2) {
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
          r2 += enzo::pow(z - BubbleCenter[2], 2.0);
        }

        celldist = enzo::pow(r2, 0.5);  // go from distance^2 to just plain distance

        // set baryon density
        BaryonField[DensNum][ELT(i, j, k)] =
            GroundDensity * exp(-1.0 * y / ScaleHeight);  // background

        if (HydroMethod == Zeus_Hydro) {                    // ZEUS
          BaryonField[TENum][ELT(i, j, k)] = GroundEnergy;  // TE = gas energy

          if (celldist < BubbleRadius)
            BaryonField[TENum][ELT(i, j, k)] += ExplosionEnergy;

        } else {  // PPM

          BaryonField[TENum][ELT(i, j, k)] = GroundEnergy;

          if (celldist < BubbleRadius)
            BaryonField[TENum][ELT(i, j, k)] += ExplosionEnergy;

          if (DualEnergyFormalism) {
            BaryonField[GENum][ELT(i, j, k)] = GroundEnergy;

            if (celldist < BubbleRadius)
              BaryonField[GENum][ELT(i, j, k)] += ExplosionEnergy;

          }  // DEF
        }  // PPM

        /* HERE WOULD BE AN APPROPRIATE PLACE TO MODIFY THE VELOCITY FIELD IF YOU NEED TO */

        /* we've messed with the total baryon energy above, so the values are no longer consistent with what was set in
	   Grid::InitializeUniformGrid.  Regardless of whether we've fiddled with the velocity or the magnetic fields, 
	   we need to add that energy back in! */

        // total energy needs to be updated to take into account gas velocity if hydro is PPM or MHD
        // in ZEUS 'total energy' is really internal energy, so we don't have to worry about this.
        if (HydroMethod != Zeus_Hydro) {
          BaryonField[TENum][ELT(i, j, k)] +=
              0.5 * enzo::pow(BaryonField[Vel1Num][ELT(i, j, k)], 2.0);
          if (GridRank > 1)
            BaryonField[TENum][ELT(i, j, k)] +=
                0.5 * enzo::pow(BaryonField[Vel2Num][ELT(i, j, k)], 2.0);
          if (GridRank > 2)
            BaryonField[TENum][ELT(i, j, k)] +=
                0.5 * enzo::pow(BaryonField[Vel3Num][ELT(i, j, k)], 2.0);

        }  // if(HydroMethod != Zeus_Hydro)

        // metallicity
        if (TestProblemData.UseMetallicityField > 0 && MetalNum != FALSE) {
          if (celldist <= BubbleRadius) {
            BaryonField[MetalNum][ELT(i, j, k)] =
                BaryonField[DensNum][ELT(i, j, k)] * TestProblemData.MetallicityField_Fraction;
          } else {
            BaryonField[MetalNum][ELT(i, j, k)] = tiny_number;
          }

          if (j % 32 == 0) {  // set lines of tracer field at constant altitude
            BaryonField[MetalNum][ELT(i, j, k)] =
                BaryonField[DensNum][ELT(i, j, k)] * TestProblemData.MetallicityField_Fraction;
          }
        }  // if(TestProblemData.UseMetallicityField>0 && MetalNum != FALSE)

      }  // for(i...)  (loop over all cells in this grid)

  if (debug) {
    enzo::print("Exiting ConductionBubbleInitialize\n");
  }

  return SUCCESS;
}
