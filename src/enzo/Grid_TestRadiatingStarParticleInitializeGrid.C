/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A RADIATING POP III STAR PARTICLE TEST)
/
/  written by: Greg Bryan
/  date:       June, 2012
/  modified1:  Danielle Skinner
/  date:       July, 2022
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

/* Initialize a Pop III radiating star-particle test grid with chemistry and RT fields.

   Purpose: Configures baryon fields, radiative-transfer photon arrays, multi-species
   primordial chemistry, optional metallicity, and a single central Pop III star
   particle for isolated R-type/D-type ionization-front and H2 photodissociation tests.

   Physics & Units: Chemical mass fractions from TestProblemData populate species
   densities (HI, HII, HeI-III, e-, H-, H2I, H2II, DI, DII, HD) in code density units,
   satisfying hydrogen/helium mass conservation and charge neutrality. Star mass is
   converted from solar masses to code particle mass-density (M_sun / dx^3 / DensityUnits),
   and star velocity is scaled from km/s via 1e5 * TimeUnits / LengthUnits.

   Algorithm Steps:
     Step 1: Validate RadiativeTransfer/MultiSpecies requirements and apply field schema.
     Step 2: Skip non-owning MPI ranks and retrieve code-to-CGS unit factors via GetUnits.
     Step 3: Allocate the central particle, baryon arrays, and radiative-transfer fields.
     Step 4: Populate uniform baryon, velocity, energy, metallicity, and species fields.
     Step 5: Initialize Pop III particle mass, position, velocity, and delay attributes.

   MPI/Residency Invariants: Field schema registration and particle-attribute count
   updates execute on all ranks before returning early on non-owning ranks; all arrays
   are initialized on the host. */
int grid::TestRadiatingStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                                  FLOAT TestStarParticleStarVelocity[],
                                                  FLOAT TestStarParticleStarPosition[],
                                                  Real TestStarParticleDensity,
                                                  Real TestStarParticleEnergy,
                                                  Real TestStarParticleVelocity[]) {
  /* declarations */

  Real CentralMass = 1.0;
  int dim, i, size;

  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, MetalNum = 0;

  int kdissH2INum = 0, kdissH2IINum = 0, kphHMNum = 0;

  Real *density_field = NULL, *HII_field = NULL, *HeII_field = NULL, *HeIII_field = NULL,
       *Temperature_field = NULL;

  // Step 1: Validate MultiSpecies/RT coupling, apply photon test schema, and map indices.

  if (RadiativeTransfer && (MultiSpecies < 1)) {
    ENZO_FAIL(
        "Grid_TestRadiatingStarParticleInitialize: Radiative Transfer but not MultiSpecies set");
  }
  const enzo::init::FieldSchema schema = enzo::init::BuildPhotonTestFieldSchema(
      GridRank, TestProblemData.UseMetallicityField != 0, "Metal_Density");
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
  kdissH2INum = schema.find_or_zero(kdissH2I);
  kdissH2IINum = schema.find_or_zero(kdissH2II);
  kphHMNum = schema.find_or_zero(kphHM);

  NumberOfPhotonPackages = 0;
  PhotonPackages.clear();

  if (NumberOfParticleAttributes < 4)
    NumberOfParticleAttributes = 4;

  // Step 2: Skip non-owning MPI ranks and retrieve CGS/code unit conversion factors.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       mu = 0.6, mu_data;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  // Step 3: Allocate the single Pop III star particle, baryon grids, and RT fields.

  NumberOfParticles = 1;
  this->AllocateNewParticles(NumberOfParticles);
  for (int attr = 0; attr < NumberOfParticleAttributes; attr++)
    ParticleAttribute[attr][0] = 0.0;
  enzo::print("Allocated {} particles\n", NumberOfParticles);

  size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  this->AllocateGrids();

  if (this->InitializeRadiativeTransferFields() == FAIL) {
    ENZO_FAIL("\nError in InitializeRadiativeTransferFields.\n");
  }

  // Step 4: Initialize uniform density, total/internal energy, and velocity fields.

  /* Populate species mass densities, charge-neutral electron density, and RT rates. */
  for (i = 0; i < size; i++) {
    BaryonField[0][i] = TestStarParticleDensity;
    BaryonField[1][i] = TestStarParticleEnergy;
  }

  /* set velocities */

  for (dim = 0; dim < GridRank; dim++)
    for (i = 0; i < size; i++)
      BaryonField[vel + dim][i] = TestStarParticleVelocity[dim];

  /* Set internal energy if necessary. */

  if (DualEnergyFormalism)
    for (i = 0; i < size; i++)
      BaryonField[2][i] = BaryonField[1][i];

  /* Populate species mass densities, charge-neutral electron density, and RT rates. */
  for (i = 0; i < size; i++) {
    if (MultiSpecies > 0) {
      BaryonField[HIINum][i] = TestProblemData.HII_Fraction *
                               TestProblemData.HydrogenFractionByMass * TestStarParticleDensity;

      BaryonField[HeIINum][i] = TestProblemData.HeII_Fraction * TestStarParticleDensity *
                                (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeIIINum][i] = TestProblemData.HeIII_Fraction * TestStarParticleDensity *
                                 (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeINum][i] =
          (1.0 - TestProblemData.HydrogenFractionByMass) * TestStarParticleDensity -
          BaryonField[HeIINum][i] - BaryonField[HeIIINum][i];

      if (MultiSpecies > 1) {
        BaryonField[HMNum][i] = TestProblemData.HM_Fraction * BaryonField[HIINum][i];

        BaryonField[H2INum][i] = TestProblemData.H2I_Fraction * BaryonField[0][i] *
                                 TestProblemData.HydrogenFractionByMass;

        BaryonField[H2IINum][i] = TestProblemData.H2II_Fraction * 2.0 * BaryonField[HIINum][i];

        if (RadiativeTransfer) {
          BaryonField[kdissH2INum][i] = 0.0;
          BaryonField[kphHMNum][i] = 0.0;
          BaryonField[kdissH2IINum][i] = 0.0;
        }
      }

      /* Close neutral HI by subtracting ionized/molecular H species, then enforce charge
         neutrality for e- (accounting for 0.25*HeII, 0.5*HeIII, 0.5*H2II, -HM) and D. */
      BaryonField[HINum][i] =
          TestProblemData.HydrogenFractionByMass * BaryonField[0][i] - BaryonField[HIINum][i];
      if (MultiSpecies > 1)
        BaryonField[HINum][i] -=
            (BaryonField[HMNum][i] + BaryonField[H2IINum][i] + BaryonField[H2INum][i]);

      BaryonField[DeNum][i] =
          BaryonField[HIINum][i] + 0.25 * BaryonField[HeIINum][i] + 0.5 * BaryonField[HeIIINum][i];
      if (MultiSpecies > 1)
        BaryonField[DeNum][i] += 0.5 * BaryonField[H2IINum][i] - BaryonField[HMNum][i];

      if (MultiSpecies > 2) {
        BaryonField[DINum][i] = TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HINum][i];
        BaryonField[DIINum][i] = TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HIINum][i];
        BaryonField[HDINum][i] =
            0.75 * TestProblemData.DeuteriumToHydrogenRatio * BaryonField[H2INum][i];
      }

    }  // if(TestProblemData.MultiSpecies)

    // metallicity fields
    if (TestProblemData.UseMetallicityField) {
      BaryonField[MetalNum][i] =
          TestProblemData.MetallicityField_Fraction * TestStarParticleDensity;
    }

    if (MultiSpecies) {
      mu_data =
          0.25 * (BaryonField[HeINum][i] + BaryonField[HeIINum][i] + BaryonField[HeIIINum][i]) +
          BaryonField[HINum][i] + BaryonField[HIINum][i] + BaryonField[DeNum][i];
      if (MultiSpecies > 1)
        mu_data += BaryonField[HMNum][i] + 0.5 * (BaryonField[H2INum][i] + BaryonField[H2IINum][i]);
      mu_data = BaryonField[0][i] / mu_data;
    } else
      mu_data = mu;

  }  // for (i = 0; i < size; i++)

  // Step 5: Convert star mass to code units and initialize the central Pop III particle.

  CentralMass = TestStarParticleStarMass * SolarMass * pow(LengthUnits * CellWidth[0][0], -3.0) /
                DensityUnits;

  enzo::print("Central Mass: {:f} \n", CentralMass);

  for (i = 0; i < NumberOfParticles; i++) {
    ParticleNumber[i] = i;
    ParticleType[i] = -PopIII;
    ParticleAttribute[0][i] = Time + 1e-7;
    ParticleAttribute[1][i] = StarMakerExplosionDelayTime;
  }
  ParticleMass[0] = CentralMass;

  // Position in normalized box coordinates (+0.5 cell offset); velocity in km/s -> code.
  for (dim = 0; dim < GridRank; dim++) {
    ParticlePosition[dim][0] =
        TestStarParticleStarPosition[dim] * (DomainLeftEdge[dim] + DomainRightEdge[dim]) +
        0.5 * CellWidth[0][0];
    ParticleVelocity[dim][0] = TestStarParticleStarVelocity[dim] * 1e5 * TimeUnits / LengthUnits;
  }

  if (STARFEED_METHOD(UNIGRID_STAR))
    ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
  if (STARFEED_METHOD(MOM_STAR)) {
    if (StarMakerExplosionDelayTime >= 0.0)
      ParticleAttribute[1][0] = 1.0;
    else
      ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
  }

  ParticleAttribute[2][0] = 0.0;  // Metal fraction
  ParticleAttribute[3][0] = 0.0;  // metalfSNIa

  delete[] density_field;
  delete[] HII_field;
  delete[] HeII_field;
  delete[] HeIII_field;
  delete[] Temperature_field;

  return SUCCESS;
}
