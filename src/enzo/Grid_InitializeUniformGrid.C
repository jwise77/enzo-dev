/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID TO A UNIFORM POOL OF GAS)
/
/  written by: Greg Bryan
/  date:       February, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoChemicalRegistry.h"

// Purpose:
//   Initializes a uniform-state grid for hydro, MHD, cosmic-ray, primordial
//   multispecies, metallicity, and Glover chemical network test problems in code units.
//
// Physics & Chemical Setup:
//   Populates uniform density, total/internal energy, velocity, optional cosmic-ray
//   energy, cell-centered and staggered CT magnetic fields (Bfield1-3, PhiField,
//   MagneticField), and chemical mass-fraction densities from TestProblemData. Sets
//   neutral HI and HeI by subtracting ionized/molecular species to conserve total
//   hydrogen and helium mass, and computes scaled electron density m_p*n_e using 0.25
//   and 0.5 mass-to-charge weights for HeII and HeIII.
//
// Algorithm Steps:
//   Step 1: Register the uniform-grid field schema on all ranks and resolve all field
//           indices (returning early if this grid is owned by another MPI rank).
//   Step 2: Allocate baryon/CT arrays on the owning rank and fill bulk hydro,
//           cosmic-ray, dual-energy, and cell-centered MHD fields.
//   Step 3: Populate MultiSpecies, metallicity, and Glover chemical network fields in
//           each cell, preserving species mass and charge balance.
//   Step 4: Initialize chemical tracer fields and staggered MHD-CT face magnetic fields.
//
// Residency & Invariants:
//   Schema registration executes on all MPI ranks; grid allocation and field writes
//   execute only on ProcessorNumber == MyProcessorNumber in host CPU memory.
int grid::InitializeUniformGrid(Real UniformDensity, Real UniformTotalEnergy,
                                Real UniformInternalEnergy, Real UniformVelocity[],
                                Real UniformBField[], Real UniformCR) {
  /* declarations */

  int dim, i, j, k, index, size, field, GCM;

  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, MetalNum = 0, MetalIaNum = 0,
      MetalIINum = 0, B1Num = 0, PhiNum = 0, CRNum = 0;

  int CINum = 0, CIINum = 0, OINum = 0, OIINum = 0, SiINum = 0, SiIINum = 0, SiIIINum = 0,
      CHINum = 0, CH2INum = 0, CH3IINum = 0, C2INum = 0, COINum = 0, HCOIINum = 0, OHINum = 0,
      H2OINum = 0, O2INum = 0;

  int ExtraField[2] = {0, 0};

  // Step 1: Register uniform-grid field schema and resolve hydro, MHD, CR, and species slots.

  const enzo::init::FieldSchema schema = enzo::init::BuildUniformGridFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);

  const int vel = schema.find_or_zero(Velocity1);
  B1Num = schema.find_or_zero(Bfield1);
  PhiNum = schema.find_or_zero(PhiField);
  CRNum = schema.find_or_zero(CRDensity);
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
  // Resolve metallicity, SNIa/SNII/Extra metal tracers, and Glover network field slots.
  MetalNum = schema.find_or_zero(Metallicity);
  MetalIaNum = schema.find_or_zero(MetalSNIaDensity);
  MetalIINum = schema.find_or_zero(MetalSNIIDensity);
  ExtraField[0] = schema.find_or_zero(ExtraType0);
  ExtraField[1] = schema.find_or_zero(ExtraType1);
  COINum = schema.find_or_zero(COIDensity);
  CINum = schema.find_or_zero(CIDensity);
  CIINum = schema.find_or_zero(CIIDensity);
  OINum = schema.find_or_zero(OIDensity);
  OIINum = schema.find_or_zero(OIIDensity);
  SiINum = schema.find_or_zero(SiIDensity);
  SiIINum = schema.find_or_zero(SiIIDensity);
  SiIIINum = schema.find_or_zero(SiIIIDensity);
  CHINum = schema.find_or_zero(CHIDensity);
  CH2INum = schema.find_or_zero(CH2IDensity);
  CH3IINum = schema.find_or_zero(CH3IIDensity);
  C2INum = schema.find_or_zero(C2IDensity);
  HCOIINum = schema.find_or_zero(HCOIIDensity);
  OHINum = schema.find_or_zero(OHIDensity);
  H2OINum = schema.find_or_zero(H2OIDensity);
  O2INum = schema.find_or_zero(O2IDensity);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Step 2: Allocate grids on owning rank and set bulk hydro, CR, and cell-centered MHD.

  size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  this->AllocateGrids();

  /* set density, total energy */

  for (i = 0; i < size; i++) {
    BaryonField[0][i] = UniformDensity;
    BaryonField[1][i] = UniformTotalEnergy;
    if (CRModel)
      BaryonField[CRNum][i] = UniformCR;
  }

  /* set velocities */

  for (dim = 0; dim < GridRank; dim++)
    for (i = 0; i < size; i++)
      BaryonField[vel + dim][i] = UniformVelocity[dim];

  /* Set internal energy if necessary. */

  if (DualEnergyFormalism)
    for (i = 0; i < size; i++)
      BaryonField[2][i] = UniformInternalEnergy;

  if (enzo::hydro::is_mhd(HydroMethod)) {
    for (dim = 0; dim < 3; dim++)
      for (i = 0; i < size; i++)
        BaryonField[B1Num + dim][i] = UniformBField[dim];
    if (HydroMethod == MHD_RK) {
      for (i = 0; i < size; i++)
        BaryonField[PhiNum][i] = 0.;
    }
  }

  // Step 3: Populate MultiSpecies, metallicity, and Glover chemistry fields per cell.
  for (i = 0; i < size; i++) {
    // Set multispecies fields!
    // this attempts to set them such that species conservation is maintained,
    // using the method in CosmologySimulationInitializeGrid.C
    if (TestProblemData.MultiSpecies) {
      BaryonField[HIINum][i] =
          TestProblemData.HII_Fraction * TestProblemData.HydrogenFractionByMass * UniformDensity;

      BaryonField[HeIINum][i] = TestProblemData.HeII_Fraction * UniformDensity *
                                (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeIIINum][i] = TestProblemData.HeIII_Fraction * UniformDensity *
                                 (1.0 - TestProblemData.HydrogenFractionByMass);

      BaryonField[HeINum][i] = (1.0 - TestProblemData.HydrogenFractionByMass) * UniformDensity -
                               BaryonField[HeIINum][i] - BaryonField[HeIIINum][i];

      if (TestProblemData.MultiSpecies > 1) {
        BaryonField[HMNum][i] = TestProblemData.HM_Fraction * BaryonField[HIINum][i];

        BaryonField[H2INum][i] = TestProblemData.H2I_Fraction * BaryonField[0][i] *
                                 TestProblemData.HydrogenFractionByMass;

        BaryonField[H2IINum][i] = TestProblemData.H2II_Fraction * 2.0 * BaryonField[HIINum][i];
      }

      // HI density is calculated by subtracting off the various ionized fractions
      // from the total
      BaryonField[HINum][i] =
          TestProblemData.HydrogenFractionByMass * BaryonField[0][i] - BaryonField[HIINum][i];
      if (TestProblemData.MultiSpecies > 1)
        BaryonField[HINum][i] -=
            (BaryonField[HMNum][i] + BaryonField[H2IINum][i] + BaryonField[H2INum][i]);

      // Electron "density" (remember, this is a factor of m_p/m_e scaled from the 'normal'
      // density for convenience) is calculated by summing up all of the ionized species.
      // The factors of 0.25 and 0.5 in front of HeII and HeIII are to fix the fact that we're
      // calculating mass density, not number density (because the BaryonField values are 4x as
      // heavy for helium for a single electron)
      BaryonField[DeNum][i] =
          BaryonField[HIINum][i] + 0.25 * BaryonField[HeIINum][i] + 0.5 * BaryonField[HeIIINum][i];
      if (TestProblemData.MultiSpecies > 1)
        BaryonField[DeNum][i] += 0.5 * BaryonField[H2IINum][i] - BaryonField[HMNum][i];

      // Set deuterium species (assumed to be a negligible fraction of the total, so not
      // counted in the conservation)
      if (TestProblemData.MultiSpecies > 2) {
        BaryonField[DINum][i] = TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HINum][i];
        BaryonField[DIINum][i] = TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HIINum][i];
        BaryonField[HDINum][i] =
            0.75 * TestProblemData.DeuteriumToHydrogenRatio * BaryonField[H2INum][i];
      }

    }  // if(TestProblemData.MultiSpecies)

    // metallicity fields (including 'extra' metal fields)
    if (TestProblemData.UseMetallicityField) {
      BaryonField[MetalNum][i] = TestProblemData.MetallicityField_Fraction * UniformDensity;

      if (StarMakerTypeIaSNe)
        BaryonField[MetalIaNum][i] = TestProblemData.MetallicitySNIaField_Fraction * UniformDensity;

      if (StarMakerTypeIISNeMetalField)
        BaryonField[MetalIINum][i] = 0.0;

      if (TestProblemData.MultiMetals == 1) {
        BaryonField[ExtraField[0]][i] = TestProblemData.MultiMetalsField1_Fraction * UniformDensity;
        BaryonField[ExtraField[1]][i] = TestProblemData.MultiMetalsField2_Fraction * UniformDensity;
      }
    }  // if(TestProblemData.UseMetallicityField)

    // simon glover chemistry stuff
    if (TestProblemData.GloverChemistryModel) {
      Real tempHM, tempH2II;

      GCM = TestProblemData.GloverChemistryModel;  // purely for convenience

      BaryonField[HIINum][i] =
          TestProblemData.HII_Fraction * TestProblemData.HydrogenFractionByMass * UniformDensity;
      BaryonField[H2INum][i] =
          TestProblemData.H2I_Fraction * BaryonField[0][i] * TestProblemData.HydrogenFractionByMass;

      tempHM = TestProblemData.HM_Fraction * BaryonField[HIINum][i];

      tempH2II = TestProblemData.H2II_Fraction * 2.0 * BaryonField[HIINum][i];

      BaryonField[HINum][i] =
          TestProblemData.HydrogenFractionByMass * BaryonField[0][i] - BaryonField[HIINum][i];
      BaryonField[HINum][i] -= (tempHM + tempH2II + BaryonField[H2INum][i]);

      if ((GCM == 1) || (GCM == 2) || (GCM == 3) || (GCM == 7)) {
        BaryonField[DINum][i] = TestProblemData.DI_Fraction * UniformDensity;
        BaryonField[DIINum][i] = TestProblemData.DII_Fraction * UniformDensity;
        BaryonField[HDINum][i] = TestProblemData.HDI_Fraction * UniformDensity;
        BaryonField[HeIINum][i] = TestProblemData.HeII_Fraction * UniformDensity *
                                  (1.0 - TestProblemData.HydrogenFractionByMass);
        BaryonField[HeIIINum][i] = TestProblemData.HeIII_Fraction * UniformDensity *
                                   (1.0 - TestProblemData.HydrogenFractionByMass);
        BaryonField[HeINum][i] = (1.0 - TestProblemData.HydrogenFractionByMass) * UniformDensity -
                                 BaryonField[HeIINum][i] - BaryonField[HeIIINum][i];
      }

      // Populate heavy-element and molecular Glover tracers (CO, C, O, Si, CHx, OH, H2O, O2).
      if ((GCM == 3) || (GCM == 5) || (GCM == 7))
        BaryonField[COINum][i] = TestProblemData.COI_Fraction * UniformDensity;

      if ((GCM == 2) || (GCM == 3) || (GCM == 7)) {
        BaryonField[CINum][i] = TestProblemData.CI_Fraction * UniformDensity;
        BaryonField[CIINum][i] = TestProblemData.CII_Fraction * UniformDensity;
        BaryonField[OINum][i] = TestProblemData.OI_Fraction * UniformDensity;
        BaryonField[OIINum][i] = TestProblemData.OII_Fraction * UniformDensity;
      }

      if ((GCM == 2) || (GCM == 3)) {
        BaryonField[SiINum][i] = TestProblemData.SiI_Fraction * UniformDensity;
        BaryonField[SiIINum][i] = TestProblemData.SiII_Fraction * UniformDensity;
        BaryonField[SiIIINum][i] = TestProblemData.SiIII_Fraction * UniformDensity;
      }

      if ((GCM == 3) || (GCM == 7)) {
        BaryonField[CHINum][i] = TestProblemData.CHI_Fraction * UniformDensity;
        BaryonField[CH2INum][i] = TestProblemData.CH2I_Fraction * UniformDensity;
        BaryonField[CH3IINum][i] = TestProblemData.CH3II_Fraction * UniformDensity;
        BaryonField[C2INum][i] = TestProblemData.C2I_Fraction * UniformDensity;
        BaryonField[HCOIINum][i] = TestProblemData.HCOII_Fraction * UniformDensity;
        BaryonField[OHINum][i] = TestProblemData.OHI_Fraction * UniformDensity;
        BaryonField[H2OINum][i] = TestProblemData.H2OI_Fraction * UniformDensity;
        BaryonField[O2INum][i] = TestProblemData.O2I_Fraction * UniformDensity;
      }

    }  // if(TestProblemData.GloverChemistryModel)

  }  // for (i = 0; i < size; i++)

  // Step 4: Initialize chemical tracer fields and staggered CT face magnetic fields.
  enzo::chem::InitializeGridChemicalTracerFields(*this);

  if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
    for (field = 0; field < 3; field++)
      for (k = 0; k < MagneticDims[field][2]; k++)
        for (j = 0; j < MagneticDims[field][1]; j++)
          for (i = 0; i < MagneticDims[field][0]; i++) {
            index = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * k);
            MagneticField[field][index] = UniformBField[field];
          }
  }  // if(UseMHDCT == TRUE)

  return SUCCESS;
}
