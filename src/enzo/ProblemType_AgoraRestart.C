/***********************************************************************
/
/  Agora isolated galaxy restart
/
/  written by: Nathan Goldbaum
/  date:       March, 2013
/
/  PURPOSE:
/  https://sites.google.com/site/projectagoraworkspace/metagroup1/group2
/  https://www.dropbox.com/sh/1xzt1rysy9v3a9l/AAAHZyjrfTz88aG12H0Q_Rqla
/
************************************************************************/

#ifdef NEW_PROBLEM_TYPES
#include <stdio.h>
#include <iostream>
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "ProblemType.h"
#include "EventHooks.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

#define VCIRC_TABLE_LENGTH 10000

void mt_init(unsigned int seed);
inline int nlines(const char *fname);

// Counts newline characters in ASCII file fname (must be readable) for array sizing.
int nlines(const char *fname) {
  FILE *fptr = fopen(fname, "r");
  int ch, n = 0;

  do {
    ch = fgetc(fptr);
    if (ch == '\n')
      n++;
  } while (ch != EOF);

  fclose(fptr);
  if (debug)
    enzo::print(stderr, "Read {} lines \n", n);
  return n;
}

class ProblemType_AgoraRestart;

class AgoraRestartGrid : private grid {
  friend class ProblemType_AgoraRestart;
};

class ProblemType_AgoraRestart : public EnzoProblemType {
 private:
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT CenterPosition[MAX_DIMENSION];
  Real Bfield[MAX_DIMENSION];
  FLOAT ScaleLength;
  FLOAT ScaleHeight;
  Real DiskMass;
  Real GasFraction;
  Real DiskTemperature;
  Real DiskMetallicity;
  Real HaloMass;
  Real HaloTemperature;
  Real HaloMetallicity;
  FLOAT VCircRadius[VCIRC_TABLE_LENGTH];
  Real VCircVelocity[VCIRC_TABLE_LENGTH];
  int RefineAtStart;

 public:
  ProblemType_AgoraRestart() : EnzoProblemType() {
    if (MyProcessorNumber == 0)
      std::cout << "Creating problem type Agora Restart" << std::endl;
  }

  ~ProblemType_AgoraRestart() {}

  virtual int InitializeFromRestart(HierarchyEntry &TopGrid, TopGridData &MetaData) {
    return SUCCESS;
  }

  // Purpose: Initializes an AGORA isolated-galaxy restart simulation from parameter inputs,
  // an empirical circular-velocity table, uniform top-grid setup, and optional AMR start-up.
  //
  // Physics & Units: Reads AgoraRestart* defaults matching the AGORA isolated galaxy setup
  // (nominal velocity in km/s, mass in 10^9 Msun, length in kpc, temperature in K; disk/halo
  // parameters are interpreted in code units inside InitializeGrid, while ReadInVcircData
  // and ReadParticlesFromFile convert kpc, km/s, and 10^9 Msun inputs into CGS/code units).
  //
  // Algorithm Steps:
  //   Step 1: Enforce 3D, assign defaults, and parse AgoraRestart* / TestProblem* parameters.
  //   Step 2: Load the radial circular-velocity table (vcirc.dat) into CGS arrays.
  //   Step 3: Initialize the uniform root grid, populate gas and particles, and refine.
  //   Step 4: Echo active configuration parameters to Outfptr on the root rank.
  //
  // Residency & Invariants: Collective on TopGrid and RefineHierarchyAtStart across all MPI
  // ranks; Outfptr parameter logging executes on ROOT_PROCESSOR only; CPU-only.
  virtual int InitializeSimulation(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
    if (debug) {
      enzo::print("Entering AgoraRestartInitialize\n");
      fflush(stdout);
    }

    /* local declarations */

    char line[MAX_LINE_LENGTH];
    int i, ret;

    /* make sure it is 3D */

    if (MetaData.TopGridRank != 3) {
      enzo::print("Cannot do AcoraRestart in {} dimension(s)\n", MetaData.TopGridRank);
      ENZO_FAIL("Agora Restart simulations must be 3D!");
    }

    for (i = 0; i < MAX_DIMENSION; i++) {
      this->CenterPosition[i] = 0.5;
      this->Bfield[i] = 0.;
    }

    // These come from Oscar's sample output.  The units are:
    // Velocity: km/s
    // Mass: 10^9 Msun
    // Length: kpc
    // Temperature: K
    this->ScaleLength = .0343218;
    this->ScaleHeight = .00343218;
    this->DiskMass = 42.9661;
    this->GasFraction = 0.2;
    this->DiskTemperature = 1e4;
    this->DiskMetallicity = 0.0;
    this->HaloMass = 0.10000;
    this->HaloTemperature = this->DiskTemperature;
    this->HaloMetallicity = 0.0;
    this->RefineAtStart = TRUE;

    // set this from global data (kind of a hack)
    TestProblemData.MultiSpecies = MultiSpecies;

    // Step 1: Parse AgoraRestart* parameters and test-problem species fractions.
    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret = 0;
      ret += enzo::read_param_array(line, "AgoraRestartCenterPosition", CenterPosition, 3);
      ret += enzo::read_param(line, "AgoraRestartScaleLength", ScaleLength);
      ret += enzo::read_param(line, "AgoraRestartScaleHeight", ScaleHeight);
      ret += enzo::read_param(line, "AgoraRestartDiskMass", DiskMass);
      ret += enzo::read_param(line, "AgoraRestartGasFraction", GasFraction);
      ret += enzo::read_param(line, "AgoraRestartDiskTemperature", DiskTemperature);
      ret += enzo::read_param(line, "AgoraRestartDiskMetallicity", DiskMetallicity);
      ret += enzo::read_param(line, "AgoraRestartHaloMass", HaloMass);
      ret += enzo::read_param(line, "AgoraRestartHaloTemperature", HaloTemperature);
      ret += enzo::read_param(line, "AgoraRestartHaloMetallicity", HaloMetallicity);
      ret += enzo::read_param_array(line, "AgoraRestartMagneticField", Bfield, 3);

      // Refinement toggle, primordial chemistry fractions, and metallicity field flag.
      ret += enzo::read_param(line, "AgoraRestartRefineAtStart", RefineAtStart);
      ret += enzo::read_param(line, "AgoraRestartHydrogenFractionByMass",
                              TestProblemData.HydrogenFractionByMass);
      ret += enzo::read_param(line, "AgoraRestartHeliumFractionByMass",
                              TestProblemData.HeliumFractionByMass);
      ret += enzo::read_param(line, "AgoraRestartMetalFractionByMass",
                              TestProblemData.MetalFractionByMass);
      ret += enzo::read_param(line, "AgoraRestartDeuteriumToHydrogenRatio",
                              TestProblemData.DeuteriumToHydrogenRatio);
      ret += enzo::read_param(line, "AgoraRestartInitialHIFraction", TestProblemData.HI_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialHIIFraction", TestProblemData.HII_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialHeIFraction", TestProblemData.HeI_Fraction);
      ret +=
          enzo::read_param(line, "AgoraRestartInitialHeIIFraction", TestProblemData.HeII_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialHeIIIFraction",
                              TestProblemData.HeIII_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialHMFraction", TestProblemData.HM_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialH2IFraction", TestProblemData.H2I_Fraction);
      ret +=
          enzo::read_param(line, "AgoraRestartInitialH2IIFraction", TestProblemData.H2II_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialDIFraction", TestProblemData.DI_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialDIIFraction", TestProblemData.DII_Fraction);
      ret += enzo::read_param(line, "AgoraRestartInitialHDIFraction", TestProblemData.HDI_Fraction);
      ret += enzo::read_param(line, "AgoraRestartUseMetallicityField",
                              TestProblemData.UseMetallicityField);

      if (ret == 0 && strstr(line, "=") &&
          (strstr(line, "AgoraRestart") || strstr(line, "TestProblem")) && line[0] != '#' &&
          MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr,
                    "*** warning: the following parameter line from AgoraRestart was not "
                    "interpreted:\n{}\n",
                    line);

    }  // end input from parameter file

    // Step 2: Load the radial circular-velocity table (vcirc.dat) for disk rotation.
    this->ReadInVcircData();

    // Step 3: Initialize the uniform top grid, populate gas and particles, and refine.

    Real dummy_density = 1.0;
    Real dummy_gas_energy = 1.0;  // Only used if DualEnergyFormalism is True
    Real dummy_total_energy = 1.0;
    Real dummy_velocity[3] = {0.0, 0.0, 0.0};
    Real dummy_b_field[3] = {1e-20, 1e-20, 1e-20};  // Only set if HydroMethod = mhd_rk

    if (this->InitializeUniformGrid(TopGrid.GridData, dummy_density, dummy_total_energy,
                                    dummy_gas_energy, dummy_velocity, dummy_b_field) == FAIL) {
      ENZO_FAIL("Error in InitializeUniformGrid");
    }

    this->InitializeGrid(TopGrid.GridData, TopGrid, MetaData);

    this->InitializeParticles(TopGrid.GridData, TopGrid, MetaData);

    /* Convert minimum initial overdensity for refinement to mass
       (unless MinimumMass itself was actually set). */

    enzo::init::SetDefaultMinMassForRefinement(MetaData);

    /* If requested, refine the grid to the desired level. */

    if (RefineAtStart) {
      enzo::init::RefineAtStartOptions opts;
      opts.project_to_parent = false;
      if (enzo::init::RefineHierarchyAtStart(
              MetaData, TopGrid,
              [&](grid *subgrid, int /*child_level*/) {
                if (this->InitializeGrid(subgrid, TopGrid, MetaData) == FAIL) {
                  ENZO_FAIL("Error in AgoraRestart->InitializeGrid");
                }
                return SUCCESS;
              },
              opts) == FAIL) {
        return FAIL;
      }
    }

    /* set up field names and units */
    enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

    // Step 4: Echo active AgoraRestart parameters to Outfptr on the root rank.
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "AgoraRestartCenterPosition          = {:f} {:f} {:f}\n",
                  CenterPosition[0], CenterPosition[1], CenterPosition[2]);
      enzo::print(Outfptr, "AgoraRestartMagneticField           = {:f} {:f} {:f}", Bfield[0],
                  Bfield[1], Bfield[2]);
      enzo::print(Outfptr, "AgoraRestartScaleLength             = {:f}\n", ScaleLength);
      enzo::print(Outfptr, "AgoraRestartScaleHeight             = {:f}\n", ScaleHeight);
      enzo::print(Outfptr, "AgoraRestartDiskMass                = {:f}\n", DiskMass);
      enzo::print(Outfptr, "AgoraRestartGasFraction             = {:f}\n", GasFraction);
      enzo::print(Outfptr, "AgoraRestartDiskTemperature         = {:f}\n", DiskTemperature);
      enzo::print(Outfptr, "AgoraRestartHaloMass                = {:f}\n", HaloMass);
      enzo::print(Outfptr, "AgoraRestartHaloTemperature         = {:f}\n", HaloTemperature);
      enzo::print(Outfptr, "AgoraRestartRefineAtStart           = {}\n", RefineAtStart);
      enzo::print(Outfptr, "AgoraRestartHydrogenFractionByMass = {:f}\n",
                  TestProblemData.HydrogenFractionByMass);
      enzo::print(Outfptr, "AgoraRestartHeliumFractionByMass = {:f}\n",
                  TestProblemData.HeliumFractionByMass);
      enzo::print(Outfptr, "AgoraRestartMetalFractionByMass = {:f}\n",
                  TestProblemData.MetalFractionByMass);
      // Echo primordial species mass and ionization fractions to Outfptr.
      enzo::print(Outfptr, "AgoraRestartInitialHIFraction  = {:f}\n", TestProblemData.HI_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHIIFraction  = {:f}\n",
                  TestProblemData.HII_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHeIFraction  = {:f}\n",
                  TestProblemData.HeI_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHeIIFraction  = {:f}\n",
                  TestProblemData.HeII_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHeIIIIFraction  = {:f}\n",
                  TestProblemData.HeIII_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHMFraction  = {:f}\n", TestProblemData.HM_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialH2IFraction  = {:f}\n",
                  TestProblemData.H2I_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialH2IIFraction  = {:f}\n",
                  TestProblemData.H2II_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialDIFraction  = {:f}\n", TestProblemData.DI_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialDIIFraction  = {:f}\n",
                  TestProblemData.DII_Fraction);
      enzo::print(Outfptr, "AgoraRestartInitialHDIFraction  = {:f}\n",
                  TestProblemData.HDI_Fraction);
      enzo::print(Outfptr, "AgoraRestartUseMetallicityField  = {}\n",
                  TestProblemData.UseMetallicityField);
    }

    return SUCCESS;

  }  // InitializeSimulation

  // Purpose: Populates baryon density, velocity, energy, optional primordial chemistry,
  // metallicity, and MHD fields on a single grid patch for the AGORA disk-halo model.
  //
  // Physics & Units: Evaluates an exponential gas disk rho(r, z) = RhoZero * exp(-r/h_R) *
  // exp(-|z|/h_z) cell-averaged via 5-point 3D Gauss-Legendre quadrature (gauss_mass), embedded
  // in a uniform static halo; the higher thermal-pressure phase (P_halo > P_disk) sets each
  // cell's state. Disk rotation interpolates VCircVelocity(xy_radius) in cm/s and divides by
  // VelocityUnits.
  //
  // Algorithm Steps:
  //   Step 1: Fetch CGS-to-code units and identify hydro, MHD, species, and metal field slots.
  //   Step 2: Compute mean molecular weight mu and global disk/halo reference energies/densities.
  //   Step 3: Loop over cells, selecting halo or rotating disk state and seeding tracers.
  //
  // Residency & Invariants: No-op when thisgrid->ProcessorNumber != MyProcessorNumber; adds
  // kinetic (unless Zeus_Hydro) and magnetic (MHD_RK) specific energies to TotalEnergy.
  int InitializeGrid(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
    if (debug)
      enzo::print("Entering AgoraRestart InitializeGrid\n");

    AgoraRestartGrid *thisgrid = static_cast<AgoraRestartGrid *>(thisgrid_orig);

    if (thisgrid->ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    // Step 1: Retrieve CGS-to-code unit conversions and locate baryon/species/metal slots.
    Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;
    double MassUnits = 1;

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, thisgrid->Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }

    /* Identify physical quantities */
    int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num, PhiNum, MetalNum;

    int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;

    if (thisgrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                             B1Num, B2Num, B3Num, PhiNum) == FAIL) {
      enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
      ENZO_FAIL("");
    }

    if (TestProblemData.MultiSpecies)
      if (thisgrid->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                          H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL)
        ENZO_FAIL("Error in grid->IdentifySpeciesFields.");

    int MetallicityField = FALSE;
    if ((MetalNum = FindField(Metallicity, thisgrid->FieldType, thisgrid->NumberOfBaryonFields)) !=
        -1)
      MetallicityField = TRUE;
    else
      MetalNum = 0;

    int dim, i, j, k, size, index = 0;
    Real RhoZero, DiskGasEnergy, DiskDensity, HaloGasEnergy, HaloDensity, BoxVolume, vcirc, mu;
    FLOAT x, y, z, radius, xy_radius, cellwidth;

    /* Compute size of this grid */
    size = 1;
    for (dim = 0; dim < thisgrid->GridRank; dim++)
      size *= thisgrid->GridDimension[dim];
    cellwidth = thisgrid->CellWidth[0][0];

    /* Compute the size of the box */
    BoxVolume = 1.;
    for (dim = 0; dim < TopGrid.GridData->GetGridRank(); dim++)
      BoxVolume *= (DomainRightEdge[dim] - DomainLeftEdge[dim]);

    // Step 2: Compute mean molecular weight mu from active primordial/metal composition.
    if (TestProblemData.MultiSpecies == FALSE)
      mu = Mu;
    else {
      // Atomic hydrogen
      mu = TestProblemData.HydrogenFractionByMass *
           (TestProblemData.HI_Fraction + 2.0 * TestProblemData.HII_Fraction);

      // Helium
      mu += TestProblemData.HeliumFractionByMass / 4.0 *
            (TestProblemData.HeI_Fraction + 2.0 * TestProblemData.HeII_Fraction +
             3.0 * TestProblemData.HeIII_Fraction);

      // Molecular hydrogen, ignore Deuterium
      if (TestProblemData.MultiSpecies > 1)
        mu += TestProblemData.HydrogenFractionByMass / 2.0 *
              (TestProblemData.H2I_Fraction + 2.0 * TestProblemData.H2II_Fraction);

      // Metals
      if (TestProblemData.UseMetallicityField)
        mu += TestProblemData.MetalFractionByMass / 16.0;

      mu = enzo::pow(mu, -1);
    }

    /* Find global physical properties */
    RhoZero = this->DiskMass * this->GasFraction / (4. * pi) /
              (enzo::pow((this->ScaleLength), 2) * (this->ScaleHeight));

    HaloGasEnergy = this->HaloTemperature / mu / (Gamma - 1) / TemperatureUnits;

    HaloDensity = this->HaloMass / BoxVolume;

    DiskGasEnergy = this->DiskTemperature / mu / (Gamma - 1) / TemperatureUnits;

    // Step 3: Evaluate halo vs. rotating disk state at each cell center.
    for (k = 0; k < thisgrid->GridDimension[2]; k++) {
      for (j = 0; j < thisgrid->GridDimension[1]; j++) {
        for (i = 0; i < thisgrid->GridDimension[0]; i++, index++) {
          /* Compute position */

          x = (thisgrid->CellLeftEdge[0][i] + 0.5 * thisgrid->CellWidth[0][i]) * LengthUnits;
          y = (thisgrid->CellLeftEdge[1][j] + 0.5 * thisgrid->CellWidth[1][j]) * LengthUnits;
          z = (thisgrid->CellLeftEdge[2][k] + 0.5 * thisgrid->CellWidth[2][k]) * LengthUnits;

          x -= this->CenterPosition[0] * LengthUnits;
          y -= this->CenterPosition[1] * LengthUnits;
          z -= this->CenterPosition[2] * LengthUnits;

          radius = sqrt(enzo::pow(x, 2) + enzo::pow(y, 2) + enzo::pow(z, 2));

          xy_radius = sqrt(enzo::pow(x, 2) + enzo::pow(y, 2));

          /* Find disk density, halo density and internal energy */

          DiskDensity =
              gauss_mass(RhoZero, x / LengthUnits, y / LengthUnits, z / LengthUnits, cellwidth) /
              enzo::pow(cellwidth, 3);

          if (HaloDensity * HaloTemperature > DiskDensity * DiskTemperature) {
            thisgrid->BaryonField[DensNum][index] = HaloDensity;
            thisgrid->BaryonField[TENum][index] = HaloGasEnergy;
            if (DualEnergyFormalism)
              thisgrid->BaryonField[GENum][index] = HaloGasEnergy;

            thisgrid->BaryonField[Vel1Num][index] = 0;
            thisgrid->BaryonField[Vel2Num][index] = 0;
            thisgrid->BaryonField[Vel3Num][index] = 0;

            if (TestProblemData.UseMetallicityField)
              thisgrid->BaryonField[MetalNum][index] = thisgrid->BaryonField[DensNum][index] *
                                                       TestProblemData.MetalFractionByMass *
                                                       HaloMetallicity;
          } else  // Ok, we're in the disk
          {
            thisgrid->BaryonField[DensNum][index] = DiskDensity;

            vcirc = this->InterpolateVcircTable(xy_radius);

            thisgrid->BaryonField[Vel1Num][index] = -vcirc * y / xy_radius / VelocityUnits;
            thisgrid->BaryonField[Vel2Num][index] = vcirc * x / xy_radius / VelocityUnits;
            thisgrid->BaryonField[Vel3Num][index] = 0;

            thisgrid->BaryonField[TENum][index] = DiskGasEnergy;
            if (HydroMethod != Zeus_Hydro) {
              thisgrid->BaryonField[TENum][index] +=
                  0.5 * (enzo::pow(thisgrid->BaryonField[Vel1Num][index], 2) +
                         enzo::pow(thisgrid->BaryonField[Vel2Num][index], 2) +
                         enzo::pow(thisgrid->BaryonField[Vel3Num][index], 2));
            }

            if (DualEnergyFormalism) {
              thisgrid->BaryonField[GENum][index] = DiskGasEnergy;
            }

            if (TestProblemData.UseMetallicityField) {
              thisgrid->BaryonField[MetalNum][index] = thisgrid->BaryonField[DensNum][index] *
                                                       TestProblemData.MetalFractionByMass *
                                                       DiskMetallicity;
            }
          }
          // Seed trace SNIa/SNII metal tracers and primordial H/He species densities.
          if (StarMakerTypeIaSNe) {
            int SNIaNum =
                FindField(MetalSNIaDensity, thisgrid->FieldType, thisgrid->NumberOfBaryonFields);
            if (SNIaNum != -1) {
              thisgrid->BaryonField[SNIaNum][index] =
                  thisgrid->BaryonField[DensNum][index] * 1.0e-8;
            }
          }
          if (StarMakerTypeIISNeMetalField) {
            int SNIINum =
                FindField(MetalSNIIDensity, thisgrid->FieldType, thisgrid->NumberOfBaryonFields);
            if (SNIINum != -1) {
              thisgrid->BaryonField[SNIINum][index] =
                  thisgrid->BaryonField[DensNum][index] * 1.0e-8;
            } else {
              ENZO_FAIL("Thought we would find a SNII field but did not.");
            }
          }

          if (TestProblemData.MultiSpecies) {
            thisgrid->BaryonField[HINum][index] = TestProblemData.HI_Fraction *
                                                  TestProblemData.HydrogenFractionByMass *
                                                  thisgrid->BaryonField[DensNum][index];

            thisgrid->BaryonField[HIINum][index] = TestProblemData.HII_Fraction *
                                                   TestProblemData.HydrogenFractionByMass *
                                                   thisgrid->BaryonField[DensNum][index];

            thisgrid->BaryonField[HeINum][index] = TestProblemData.HeI_Fraction *
                                                   TestProblemData.HeliumFractionByMass *
                                                   thisgrid->BaryonField[DensNum][index];

            thisgrid->BaryonField[HeIINum][index] = TestProblemData.HeII_Fraction *
                                                    TestProblemData.HeliumFractionByMass *
                                                    thisgrid->BaryonField[DensNum][index];

            thisgrid->BaryonField[HeIIINum][index] = TestProblemData.HeIII_Fraction *
                                                     TestProblemData.HeliumFractionByMass *
                                                     thisgrid->BaryonField[DensNum][index];

            // Populate H-, H2, and H2+ mass densities and adjust HII for mass balance.
            if (TestProblemData.MultiSpecies > 1) {
              thisgrid->BaryonField[HMNum][index] = TestProblemData.HM_Fraction *
                                                    TestProblemData.HydrogenFractionByMass *
                                                    thisgrid->BaryonField[DensNum][index];

              thisgrid->BaryonField[H2INum][index] = 2 * TestProblemData.H2I_Fraction *
                                                     TestProblemData.HydrogenFractionByMass *
                                                     thisgrid->BaryonField[DensNum][index];

              thisgrid->BaryonField[H2IINum][index] = 2 * TestProblemData.H2II_Fraction *
                                                      TestProblemData.HydrogenFractionByMass *
                                                      thisgrid->BaryonField[DensNum][index];
            }

            if (TestProblemData.MultiSpecies > 1)
              thisgrid->BaryonField[HIINum][index] -=
                  (thisgrid->BaryonField[HMNum][index] + thisgrid->BaryonField[H2IINum][index] +
                   thisgrid->BaryonField[H2INum][index]);

            // Electron "density" (remember, this is a factor of m_p/m_e scaled
            // from the 'normal' density for convenience) is calculated by
            // summing up all of the ionized species.  The factors of 0.25 and
            // 0.5 in front of HeII and HeIII are to fix the fact that we're
            // calculating mass density, not number density (because the
            // thisgrid->BaryonField values are 4x as heavy for helium for a single
            // electron)
            thisgrid->BaryonField[DeNum][index] = thisgrid->BaryonField[HIINum][index] +
                                                  0.25 * thisgrid->BaryonField[HeIINum][index] +
                                                  0.5 * thisgrid->BaryonField[HeIIINum][index];

            if (TestProblemData.MultiSpecies > 1)
              thisgrid->BaryonField[DeNum][index] +=
                  0.5 * thisgrid->BaryonField[H2IINum][index] - thisgrid->BaryonField[HMNum][index];

            // Set deuterium species (assumed to be a negligible fraction of the
            // total, so not counted in the conservation)
            if (TestProblemData.MultiSpecies > 2) {
              thisgrid->BaryonField[DINum][index] =
                  CoolData.DeuteriumToHydrogenRatio * thisgrid->BaryonField[HINum][index];
              thisgrid->BaryonField[DIINum][index] =
                  CoolData.DeuteriumToHydrogenRatio * thisgrid->BaryonField[HIINum][index];
              thisgrid->BaryonField[HDINum][index] =
                  0.75 * CoolData.DeuteriumToHydrogenRatio * thisgrid->BaryonField[H2INum][index];
            }
          }  // if(TestProblemData.MultiSpecies)

          if (HydroMethod == MHD_RK) {
            thisgrid->BaryonField[B1Num][index] = Bfield[0];
            thisgrid->BaryonField[B2Num][index] = Bfield[1];
            thisgrid->BaryonField[B3Num][index] = Bfield[2];

            thisgrid->BaryonField[TENum][index] +=
                0.5 *
                (enzo::pow(thisgrid->BaryonField[B1Num][index], 2) +
                 enzo::pow(thisgrid->BaryonField[B2Num][index], 2) +
                 enzo::pow(thisgrid->BaryonField[B3Num][index], 2)) /
                thisgrid->BaryonField[DensNum][index];
          }

        }  // i
      }  // j
    }  // k

    return SUCCESS;

  }  // InitializeGrid

  // Allocates particle arrays and loads bulge (STAR), disk (STAR), and halo (DARK_MATTER)
  // collisionless particles from bulge.dat, disk.dat, and halo.dat onto thisgrid, updating
  // MetaData.NumberOfParticles. Assumes ASCII files exist in the run directory; transfers
  // array ownership to thisgrid->SetParticlePointers.
  void InitializeParticles(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
    AgoraRestartGrid *thisgrid = static_cast<AgoraRestartGrid *>(thisgrid_orig);

    mt_init(thisgrid->ID);

    if (debug)
      enzo::print("Entering AgoraRestart InitializeParticles\n");

    // Determine the number of particles of each type
    int nBulge, nDisk, nHalo, nParticles;
    nBulge = nlines("bulge.dat");
    if (debug)
      enzo::print(stderr, "InitializeParticles: Number of Bulge Particles {}\n", nBulge);
    nDisk = nlines("disk.dat");
    if (debug)
      enzo::print(stderr, "InitializeParticles: Number of Disk Particles {}\n", nDisk);
    nHalo = nlines("halo.dat");
    if (debug)
      enzo::print(stderr, "InitializeParticles: Number of Halo Particles {}\n", nHalo);
    nParticles = nBulge + nDisk + nHalo;
    if (debug)
      enzo::print(stderr, "InitializeParticles: Total Number of Particles {}\n", nParticles);

    // Initialize particle arrays
    PINT *Number = new PINT[nParticles];
    int *Type = new int[nParticles];
    FLOAT *Position[MAX_DIMENSION];
    Real *Velocity[MAX_DIMENSION];
    for (int i = 0; i < thisgrid->GridRank; i++) {
      Position[i] = new FLOAT[nParticles];
      Velocity[i] = new Real[nParticles];
    }
    Real *Mass = new Real[nParticles];
    Real *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    for (int i = 0; i < NumberOfParticleAttributes; i++) {
      Attribute[i] = new Real[nParticles];
      for (int j = 0; j < nParticles; j++)
        Attribute[i][j] = FLOAT_UNDEFINED;
    }

    FLOAT dx = thisgrid->CellWidth[0][0];

    // Read them in and assign them as we go
    int count = 0;
    this->ReadParticlesFromFile(Number, Type, Position, Velocity, Mass, "bulge.dat",
                                PARTICLE_TYPE_STAR, count, dx);
    this->ReadParticlesFromFile(Number, Type, Position, Velocity, Mass, "disk.dat",
                                PARTICLE_TYPE_STAR, count, dx);
    this->ReadParticlesFromFile(Number, Type, Position, Velocity, Mass, "halo.dat",
                                PARTICLE_TYPE_DARK_MATTER, count, dx);

    thisgrid->SetNumberOfParticles(count);
    thisgrid->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
    MetaData.NumberOfParticles = count;
    if (debug)
      enzo::print(stderr, "InitializeParticles: Set Number of Particles {}\n", count);
  }

  // Computes cell-integrated disk gas mass [code mass] centered at (xpos, ypos, zpos) with
  // width cellwidth [code length] by integrating RhoZero * exp(-r/ScaleLength) *
  // exp(-|z|/ScaleHeight) using 5x5x5 Legendre-Gauss quadrature
  // (http://mathworld.wolfram.com/Legendre-GaussQuadrature.html).
  Real gauss_mass(Real RhoZero, FLOAT xpos, FLOAT ypos, FLOAT zpos, FLOAT cellwidth) {
    FLOAT EvaluationPoints[5] = {-0.90617985, -0.53846931, 0.0, 0.53846931, 0.90617985};
    FLOAT Weights[5] = {0.23692689, 0.47862867, 0.56888889, 0.47862867, 0.23692689};
    FLOAT xResult[5];
    FLOAT yResult[5];
    FLOAT r, z;
    Real Mass = 0;
    int i, j, k;

    for (i = 0; i < 5; i++) {
      xResult[i] = 0.0;
      for (j = 0; j < 5; j++) {
        yResult[j] = 0.0;
        for (k = 0; k < 5; k++) {
          r = sqrt((enzo::pow(xpos + EvaluationPoints[i] * cellwidth / 2.0, 2.0) +
                    enzo::pow(ypos + EvaluationPoints[j] * cellwidth / 2.0, 2.0)));
          z = fabs(zpos + EvaluationPoints[k] * cellwidth / 2.0);
          yResult[j] += cellwidth / 2.0 * Weights[k] * RhoZero * enzo::exp(-r / this->ScaleLength) *
                        enzo::exp(-fabs(z) / this->ScaleHeight);
        }
        xResult[i] += cellwidth / 2.0 * Weights[j] * yResult[j];
      }
      Mass += cellwidth / 2.0 * Weights[i] * xResult[i];
    }
    return Mass;
  }

  // Reads circular velocity table (r [kpc], vcirc [km/s]) from vcirc.dat into
  // VCircRadius [cm] and VCircVelocity [cm/s]; expects at most VCIRC_TABLE_LENGTH rows.
  void ReadInVcircData(void) {
    FILE *fptr;
    char line[MAX_LINE_LENGTH];
    int i = 0, ret;
    Real vcirc;
    FLOAT rad;

    fptr = fopen("vcirc.dat", "r");

    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret += enzo::scan_values(line, rad, vcirc);
      this->VCircRadius[i] = rad * kpc_cm;   // 3.08567758e21 = kpc/cm
      this->VCircVelocity[i] = vcirc * 1e5;  // 1e5 = (km/s)/(cm/s)
      i += 1;
    }

    fclose(fptr);
  }  // ReadInVcircData

  // Linearly interpolates circular velocity [cm/s] at cylindrical radius [cm] from the
  // sorted VCircRadius/VCircVelocity table; fails via ENZO_FAIL beyond table bounds.
  Real InterpolateVcircTable(FLOAT radius) {
    int i;

    for (i = 0; i < VCIRC_TABLE_LENGTH; i++)
      if (radius < this->VCircRadius[i])
        break;

    if (i == 0)
      return (VCircVelocity[i]) * (radius - VCircRadius[0]) / VCircRadius[0];
    else if (i == VCIRC_TABLE_LENGTH)
      ENZO_FAIL("Fell off the circular velocity interpolation table");

    // we know the radius is between i and i-1
    return VCircVelocity[i - 1] + (VCircVelocity[i] - VCircVelocity[i - 1]) *
                                      (radius - VCircRadius[i - 1]) /
                                      (VCircRadius[i] - VCircRadius[i - 1]);
  }

  // Appends particles of particle_type from ASCII file fname (x/y/z in kpc, vx/vy/vz in km/s,
  // mass in 10^9 Msun) into preallocated arrays starting at index c. Positions are shifted by
  // CenterPosition and converted to code length; Mass stores code mass / dx^3 (density units).
  int ReadParticlesFromFile(PINT *Number, int *Type, FLOAT *Position[], Real *Velocity[],
                            Real *Mass, const char *fname, std::int32_t particle_type, int &c,
                            FLOAT dx) {
    FILE *fptr;
    char line[MAX_LINE_LENGTH];
    int ret;
    FLOAT x, y, z;
    Real vx, vy, vz;
    double mass;

    Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;
    double MassUnits = 1;

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, 0) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }

    fptr = fopen(fname, "r");

    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret += enzo::scan_values(line, x, y, z, vx, vy, vz, mass);

      Position[0][c] = x * kpc_cm / LengthUnits + this->CenterPosition[0];
      Position[1][c] = y * kpc_cm / LengthUnits + this->CenterPosition[1];
      Position[2][c] = z * kpc_cm / LengthUnits + this->CenterPosition[2];

      Velocity[0][c] = vx * km_cm / VelocityUnits;
      Velocity[1][c] = vy * km_cm / VelocityUnits;
      Velocity[2][c] = vz * km_cm / VelocityUnits;

      // Particle masses are actually densities.
      Mass[c] = mass * 1e9 * SolarMass / MassUnits / dx / dx / dx;
      Type[c] = particle_type;
      Number[c] = c++;
    }

    fclose(fptr);

    return c;
  }  // ReadParticlesFromFile

};  // class declaration

//.. register:
namespace {
EnzoProblemType_creator_concrete<ProblemType_AgoraRestart> agora_restart("AgoraRestart");
}

#endif
