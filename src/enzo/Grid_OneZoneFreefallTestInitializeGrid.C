/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID TO A UNIFORM POOL OF GAS)
/
/  written by: Britton Smith
/  date:       February, 2008
/  modified1:
/
/  PURPOSE: Only different from InitializeUniformGrid in how 
/           species fractions are initialized.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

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
#include "EnzoProblemInitHelpers.h"

/*
 * Purpose: Initializes a 1D/2D parameter-sweep grid of uniform-density gas zones spanning a
 *   log-spaced range of internal energies (x) and metallicities (y) for one-zone freefall tests.
 *
 * Physics & Discretization: Sets uniform initial density and zero velocity, log-interpolates
 *   specific energy between [MinimumEnergy, MaximumEnergy] along i and metallicity (scaled by
 *   CoolData.SolarMetalFractionByMass) between [MinimumMetallicity, MaximumMetallicity] along j.
 *   Enforces H, He, and scaled electron mass-density conservation across MultiSpecies fields.
 *
 * Algorithm Steps:
 *   Step 1: Allocate freefall density/pressure history pointer arrays on all ranks.
 *   Step 2: Register cooling-test field schema and cache species/metal field indices.
 *   Step 3: Verify rank ownership and GridRank <= 2, query units, and allocate grids.
 *   Step 4: Populate active zones with density, log-spaced energy, and log-spaced metallicity.
 *   Step 5: Zero velocities across all cells.
 *   Step 6: Initialize MultiSpecies, electron, and deuterium mass densities with conservation.
 *
 * Residency & Invariants: History pointer arrays and field schema metadata are initialized on
 *   all MPI ranks; unit queries and field population run only on the owning rank. Inputs are in
 *   code units except dimensionless species/solar-metallicity fractions.
 */
int grid::OneZoneFreefallTestInitializeGrid(Real InitialDensity, Real MinimumEnergy,
                                            Real MaximumEnergy, Real MinimumMetallicity,
                                            Real MaximumMetallicity) {
  /* declarations */

  int dim, i, j, k, size, index;

  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, MetalNum = 0;

  // Step 1: Allocate freefall density/pressure history pointer arrays on all ranks.
  freefall_density = new Real *[3];
  freefall_pressure = new Real *[3];

  for (i = 0; i < 3; i++) {
    freefall_density[i] = NULL;
    freefall_pressure[i] = NULL;
  }

  // Step 2: Register cooling-test field schema and cache species/metal field indices.

  const enzo::init::FieldSchema schema = enzo::init::BuildCoolingTestFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);
  const int vel = schema.find_or_zero(Velocity1);
  DeNum = schema.find_or_zero(ElectronDensity);
  HINum = schema.find_or_zero(HIDensity);
  HIINum = schema.find_or_zero(HIIDensity);
  HeINum = schema.find_or_zero(HeIDensity);
  HeIINum = schema.find_or_zero(HeIIDensity);
  HeIIINum = schema.find_or_zero(HeIIIDensity);
  HMNum = schema.find_or_zero(HMDensity);
  H2INum = schema.find_or_zero(H2IDensity);
  H2IINum = schema.find_or_zero(H2IIDensity);
  DINum = schema.find_or_zero(DIDensity);
  DIINum = schema.find_or_zero(DIIDensity);
  HDINum = schema.find_or_zero(HDIDensity);
  MetalNum = schema.find_or_zero(Metallicity);

  // Step 3: Verify rank ownership and GridRank <= 2, query units, and allocate grids.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (GridRank > 2) {
    ENZO_FAIL("GridRank must be 1 or 2 for OneZoneFreefallTest.\n");
  }

  // Get the units so we can convert temperature later

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* compute size of fields */
  size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* allocate fields */

  this->AllocateGrids();

  // Step 4: Populate active zones with density, log-spaced energy, and log-spaced metallicity.

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy

        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

        BaryonField[0][index] = InitialDensity;

        /* set energy */
        BaryonField[1][index] =
            MinimumEnergy *
            enzo::pow((MaximumEnergy / MinimumEnergy),
                      (Real(i - GridStartIndex[0]) / (GridEndIndex[0] - GridStartIndex[0])));
        if (DualEnergyFormalism)
          BaryonField[2][index] = BaryonField[1][index];

        /* set metallicity */
        if (TestProblemData.UseMetallicityField && (GridRank > 1)) {
          BaryonField[MetalNum][index] =
              BaryonField[0][index] * CoolData.SolarMetalFractionByMass * MinimumMetallicity *
              enzo::pow((MaximumMetallicity / MinimumMetallicity),
                        (Real(j - GridStartIndex[1]) / (GridEndIndex[1] - GridStartIndex[1])));
          if (MultiMetals) {
            BaryonField[MetalNum + 1][index] = BaryonField[MetalNum][index];
            BaryonField[MetalNum + 2][index] = BaryonField[MetalNum][index];
          }
        }
      }
    }
  }

  // Step 5: Zero velocities across all cells.

  for (dim = 0; dim < GridRank; dim++)
    for (i = 0; i < size; i++)
      BaryonField[vel + dim][i] = 0.0;

  // Step 6: Initialize MultiSpecies, electron, and deuterium mass densities with conservation.
  for (i = 0; i < size; i++) {
    // Set multispecies fields!
    // this attempts to set them such that species conservation is maintained,
    // using the method in CosmologySimulationInitializeGrid.C
    if (MultiSpecies) {
      BaryonField[HINum][i] =
          TestProblemData.HI_Fraction * TestProblemData.HydrogenFractionByMass * BaryonField[0][i];

      BaryonField[HeINum][i] = TestProblemData.HeII_Fraction * BaryonField[0][i] *
                               (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeIINum][i] = TestProblemData.HeIII_Fraction * BaryonField[0][i] *
                                (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeIIINum][i] =
          (1.0 - TestProblemData.HydrogenFractionByMass) * BaryonField[0][i] -
          BaryonField[HeINum][i] - BaryonField[HeIINum][i];

      if (MultiSpecies > 1) {
        BaryonField[HMNum][i] = TestProblemData.HM_Fraction *
                                TestProblemData.HydrogenFractionByMass * BaryonField[0][i];

        BaryonField[H2INum][i] = 2 * TestProblemData.H2I_Fraction *
                                 TestProblemData.HydrogenFractionByMass * BaryonField[0][i];

        BaryonField[H2IINum][i] = 2 * TestProblemData.H2II_Fraction *
                                  TestProblemData.HydrogenFractionByMass * BaryonField[0][i];
      }

      // HII density is calculated by subtracting off the various ionized fractions
      // from the total
      BaryonField[HIINum][i] =
          TestProblemData.HydrogenFractionByMass * BaryonField[0][i] - BaryonField[HINum][i];
      if (MultiSpecies > 1)
        BaryonField[HIINum][i] -=
            (BaryonField[HMNum][i] + BaryonField[H2IINum][i] + BaryonField[H2INum][i]);

      // Electron "density" (remember, this is a factor of m_p/m_e scaled from the 'normal'
      // density for convenience) is calculated by summing up all of the ionized species.
      // The factors of 0.25 and 0.5 in front of HeII and HeIII are to fix the fact that we're
      // calculating mass density, not number density (because the BaryonField values are 4x as
      // heavy for helium for a single electron)
      BaryonField[DeNum][i] =
          BaryonField[HIINum][i] + 0.25 * BaryonField[HeIINum][i] + 0.5 * BaryonField[HeIIINum][i];
      if (MultiSpecies > 1)
        BaryonField[DeNum][i] += 0.5 * BaryonField[H2IINum][i] - BaryonField[HMNum][i];

      // Set deuterium species (assumed to be a negligible fraction of the total, so not
      // counted in the conservation)
      if (MultiSpecies > 2) {
        BaryonField[DINum][i] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HINum][i];
        BaryonField[DIINum][i] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HIINum][i];
        BaryonField[HDINum][i] = 0.75 * CoolData.DeuteriumToHydrogenRatio * BaryonField[H2INum][i];
      }

    }  // if(MultiSpecies)

  }  // for (i = 0; i < size; i++)

  return SUCCESS;
}
