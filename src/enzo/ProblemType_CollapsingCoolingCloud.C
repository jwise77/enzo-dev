/***********************************************************************
/
/  ROTATING CYLINDER PROBLEM TYPE
/
/  written by: Matthew Turk, Brian O'Shea
/  date:       July, 2010
/
/  PURPOSE:
/
************************************************************************/

#ifdef NEW_PROBLEM_TYPES
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <iostream>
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
#include "TopGridData.h"
#include "ProblemType.h"
#include "EventHooks.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

class ProblemType_CollapsingCoolingCloud;

class CollapsingCoolingCloudGrid : private grid {
  friend class ProblemType_CollapsingCoolingCloud;
};

/* stuff from BWO for this problem type */
void mt_init(unsigned int seed);

std::uint64_t mt_random();

void calculate_radial_profiles(Real central_density, Real central_temperature, FLOAT outer_radius);
Real dTdr(Real r, Real T);
Real Mass_of_r(Real r);
Real n_of_r(Real r);
Real dn_dr(Real r);
Real g_of_r(Real r);

#define RADIUS_BINS 2048

double mu = 1.22;

Real n_core, r_core, n0, r0, r_outer, T_center, this_radius;
Real numdens_of_r[RADIUS_BINS], radius_bins[RADIUS_BINS], T_of_r[RADIUS_BINS];

/* end of BWO stuff */

class ProblemType_CollapsingCoolingCloud : public EnzoProblemType {
 private:
  FLOAT CollapsingCoolingCloudSubgridLeft, CollapsingCoolingCloudSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT CollapsingCoolingCloudCenterPosition[MAX_DIMENSION];
  Real CollapsingCoolingCloudVelocity[3];  // gas initally at rest
  Real CollapsingCoolingCloudBField[3];    // gas initally at rest
  FLOAT CollapsingCoolingCloudRadius;
  Real CollapsingCoolingCloudLambda;
  Real CollapsingCoolingCloudExternalDensity;
  Real CollapsingCoolingCloudCentralDensity;
  Real CollapsingCoolingCloudExternalTemperature;
  Real CollapsingCoolingCloudCentralTemperature;
  Real CollapsingCoolingCloudTotalEnergy;
  int CollapsingCoolingCloudUseDensityFluctuations;
  int CollapsingCoolingCloudRandomSeedInitialize;
  int CollapsingCoolingCloudRandomSeed;
  Real CollapsingCoolingCloudFluctuationLevel;

 public:
  ProblemType_CollapsingCoolingCloud() : EnzoProblemType() {
    std::cout << "Creating problem type Collapsing Cloud" << std::endl;
  }

  ~ProblemType_CollapsingCoolingCloud() {}

  virtual int InitializeFromRestart(HierarchyEntry &TopGrid, TopGridData &MetaData) {
    return SUCCESS;
  }

  // Set up the 3D CollapsingCoolingCloud problem hierarchy from parameter
  // stream `fptr`, building the top grid and optional nested subgrids inside
  // `TopGrid` and updating `MetaData`.
  //
  // Physics and unit scaling:
  //   Integrates a cored power-law cloud in hydrostatic equilibrium via
  //   calculate_radial_profiles (returning n in cm^-3, T in K, and r in cm
  //   for an input outer_radius in pc), then converts number density by
  //   mu * mh / DensityUnits (mu = 1.22), temperature to specific internal
  //   energy by kboltz / ((Gamma - 1) * mu * mh) / (LengthUnits / TimeUnits)^2,
  //   and radius_bins by 1 / LengthUnits. Ambient top/subgrid values come from
  //   the outermost radial bin (RADIUS_BINS - 1).
  //
  // Algorithm steps (matching inline Step markers):
  //   Step 1: Verify 3D rank and assign default cloud and subgrid parameters.
  //   Step 2: Parse problem and TestProblem chemistry parameters from `fptr`.
  //   Step 3: Compute units, integrate radial profiles, convert to code units,
  //           and initialize the uniform top grid with ambient values.
  //   Step 4: Allocate and link nested refinement subgrids covering
  //           [SubgridLeft, SubgridRight], calling InitializeGrid on the
  //           finest level, and finalize the hierarchy.
  //   Step 5: Register data labels and echo active parameters to `Outfptr`.
  //
  // Residency and invariants:
  //   Host-only startup routine executed on all MPI ranks; unrecognized-key
  //   warnings and Outfptr parameter echoing run only on ROOT_PROCESSOR, while
  //   InitializeGrid executes only on each grid's owning rank.
  virtual int InitializeSimulation(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
    if (debug) {
      enzo::print("Entering CollapsingCoolingCloudInitialize\n");
      fflush(stdout);
    }

    /* local declarations */

    char line[MAX_LINE_LENGTH];
    int i, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

    // Step 1: Verify 3D rank and assign default cloud and subgrid parameters.
    /* make sure it is 3D */

    if (MetaData.TopGridRank != 3) {
      enzo::print("Cannot do CollapsingCoolingCloud in {} dimension(s)\n", MetaData.TopGridRank);
      ENZO_FAIL("");
    }

    for (i = 0; i < MAX_DIMENSION; i++)
      CollapsingCoolingCloudCenterPosition[i] = 0.5;  // right in the middle of the box

    this->CollapsingCoolingCloudVelocity[0] = this->CollapsingCoolingCloudVelocity[1] =
        this->CollapsingCoolingCloudVelocity[2] = 0.0;  // gas initally at rest
    this->CollapsingCoolingCloudBField[0] = this->CollapsingCoolingCloudBField[1] =
        this->CollapsingCoolingCloudBField[2] = 0.0;  // gas initally at rest
    this->CollapsingCoolingCloudRadius = 0.3;
    this->CollapsingCoolingCloudLambda = 0.05;
    this->CollapsingCoolingCloudCentralDensity = 100.0;
    this->CollapsingCoolingCloudExternalDensity = 1.0;
    this->CollapsingCoolingCloudCentralTemperature = 1000.0;
    this->CollapsingCoolingCloudExternalTemperature = 100.0;
    this->CollapsingCoolingCloudTotalEnergy = 1.0;

    this->CollapsingCoolingCloudUseDensityFluctuations = 0;
    this->CollapsingCoolingCloudRandomSeed = 123456789;
    this->CollapsingCoolingCloudFluctuationLevel = 0.1;

    this->CollapsingCoolingCloudRandomSeedInitialize = 0;

    /* set no subgrids by default. */

    this->CollapsingCoolingCloudSubgridLeft = 0.0;   // start of subgrid(s)
    this->CollapsingCoolingCloudSubgridRight = 0.0;  // end of subgrid(s)

    TestProblemData.MultiSpecies =
        MultiSpecies;  // set this from global data (kind of a hack, but necessary)

    // Step 2: Parse problem and TestProblem chemistry parameters from `fptr`.
    /* read input from file */

    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret = 0;

      /* read parameters specifically for radiating shock problem*/

      ret += enzo::read_param(line, "CollapsingCoolingCloudCentralDensity",
                              CollapsingCoolingCloudCentralDensity);
      ret += enzo::read_param(line, "CollapsingCoolingCloudExternalDensity",
                              CollapsingCoolingCloudExternalDensity);
      ret += enzo::read_param(line, "CollapsingCoolingCloudCentralTemperature",
                              CollapsingCoolingCloudCentralTemperature);
      ret += enzo::read_param(line, "CollapsingCoolingCloudExternalTemperature",
                              CollapsingCoolingCloudExternalTemperature);

      ret += enzo::read_param(line, "CollapsingCoolingCloudSubgridLeft",
                              CollapsingCoolingCloudSubgridLeft);
      ret += enzo::read_param(line, "CollapsingCoolingCloudSubgridRight",
                              CollapsingCoolingCloudSubgridRight);
      ret += enzo::read_param(line, "CollapsingCoolingCloudLambda", CollapsingCoolingCloudLambda);

      ret += enzo::read_param(line, "CollapsingCoolingCloudTotalEnergy",
                              CollapsingCoolingCloudTotalEnergy);

      ret += enzo::read_param(line, "CollapsingCoolingCloudRadius", CollapsingCoolingCloudRadius);
      ret += enzo::read_param_array(line, "CollapsingCoolingCloudCenterPosition",
                                    CollapsingCoolingCloudCenterPosition, 3);

      ret += enzo::read_param(line, "CollapsingCoolingCloudUseDensityFluctuations",
                              CollapsingCoolingCloudUseDensityFluctuations);
      ret += enzo::read_param(line, "CollapsingCoolingCloudRandomSeed",
                              CollapsingCoolingCloudRandomSeed);
      ret += enzo::read_param(line, "CollapsingCoolingCloudFluctuationLevel",
                              CollapsingCoolingCloudFluctuationLevel);

      ret += enzo::init::ReadTestProblemChemistryParam(line, true);

      /* if the line is suspicious, issue a warning */

      if (ret == 0 && strstr(line, "=") &&
          (strstr(line, "CollapsingCoolingCloud") || strstr(line, "TestProblem")) &&
          line[0] != '#' && MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                    line);

    }  // end input from parameter file

    // Step 3: Compute units, integrate profiles, and fill uniform top grid.
    /* Set the units. */

    Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
         VelocityUnits = 1.0;
    double MassUnits = 1.0;
    FLOAT Time = 0.0;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }
    Real EnergyUnits;
    Real TempToEnergyConversion;
    EnergyUnits = enzo::pow(LengthUnits, 2.0) / enzo::pow(TimeUnits, 2.0);
    TempToEnergyConversion = kboltz / ((Gamma - 1.0) * mu * mh);

    TempToEnergyConversion /=
        EnergyUnits;  // this times temperature gives you energy units in ENZO UNITS (K -> Enzo)

    // returns three arrays:  n(r), T(r), r, in cm^-3, Kelvin, pc respectively.
    calculate_radial_profiles(CollapsingCoolingCloudCentralDensity,
                              CollapsingCoolingCloudCentralTemperature,
                              CollapsingCoolingCloudRadius);

    // convert from number density, Kelvin, parsecs to Enzo internal units.
    for (int i = 0; i < RADIUS_BINS; i++) {
      numdens_of_r[i] *= mu * mh / DensityUnits;  // now in Enzo internal density units
      T_of_r[i] *= TempToEnergyConversion;        // now in internal energy units
      radius_bins[i] /= LengthUnits;
    }

    Real ExternalDensity, ExternalEnergy;

    ExternalDensity = numdens_of_r[RADIUS_BINS - 1];
    ExternalEnergy = T_of_r[RADIUS_BINS - 1];

    enzo::print("internal/external density/energy are:  {:e}/{:e}   {:e}/{:e}\n", numdens_of_r[0],
                numdens_of_r[RADIUS_BINS - 1], T_of_r[0], T_of_r[RADIUS_BINS - 1]);

    CollapsingCoolingCloudRadius *= pc_cm / LengthUnits;  // now in internal length units

    this->InitializeUniformGrid(TopGrid.GridData, ExternalDensity, ExternalEnergy, ExternalEnergy,
                                CollapsingCoolingCloudVelocity, CollapsingCoolingCloudBField);

    // Step 4: Allocate and link nested refinement subgrids to resolve the initial
    // region upon start-up, and populate the finest level.

    HierarchyEntry **Subgrid;
    if (MaximumRefinementLevel > 0)
      Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

    /* Create new HierarchyEntries. */

    int lev;
    for (lev = 0; lev < MaximumRefinementLevel; lev++)
      Subgrid[lev] = new HierarchyEntry;

    for (lev = 0; lev < MaximumRefinementLevel; lev++) {
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        NumberOfSubgridZones[dim] =
            enzo::nint(
                (CollapsingCoolingCloudSubgridRight - CollapsingCoolingCloudSubgridLeft) /
                ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
            int(enzo::pow(RefineBy, lev + 1));

      if (debug)
        enzo::print("CollapsingCoolingCloud:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                    NumberOfSubgridZones[0]);

      if (NumberOfSubgridZones[0] > 0) {
        /* fill them out */

        if (lev == 0)
          TopGrid.NextGridNextLevel = Subgrid[0];
        Subgrid[lev]->NextGridThisLevel = NULL;
        if (lev == MaximumRefinementLevel - 1)
          Subgrid[lev]->NextGridNextLevel = NULL;
        else
          Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];
        if (lev == 0)
          Subgrid[lev]->ParentGrid = &TopGrid;
        else
          Subgrid[lev]->ParentGrid = Subgrid[lev - 1];

        /* compute the dimensions and left/right edges for the subgrid */

        for (dim = 0; dim < MetaData.TopGridRank; dim++) {
          SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
          LeftEdge[dim] = CollapsingCoolingCloudSubgridLeft;
          RightEdge[dim] = CollapsingCoolingCloudSubgridRight;
        }

        /* create a new subgrid and initialize it */

        Subgrid[lev]->GridData = this->CreateNewUniformGrid(
            TopGrid.GridData, MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0,
            ExternalDensity, ExternalEnergy, ExternalEnergy, CollapsingCoolingCloudVelocity,
            CollapsingCoolingCloudBField);

        /* set up the initial explosion area on the finest resolution subgrid */

        if (lev == MaximumRefinementLevel - 1)
          if (this->InitializeGrid(Subgrid[lev]->GridData, TopGrid, MetaData) == FAIL) {
            ENZO_FAIL("Error in CollapsingCoolingCloudInitialize[Sub]Grid.");
          }

      } else {
        enzo::print("CollapsingCoolingCloud: single grid start-up.\n");
      }
    }

    this->FinalizeGrids(Subgrid, TopGrid, MetaData);

    // Step 5: Register field labels and echo parameters on ROOT_PROCESSOR.
    /* set up field names and units */

    enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

    /* Write parameters to parameter output file */

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "CollapsingCoolingCloudCentralDensity         = {:f}\n",
                  CollapsingCoolingCloudCentralDensity);
      enzo::print(Outfptr, "CollapsingCoolingCloudExternalDensity         = {:f}\n",
                  CollapsingCoolingCloudExternalDensity);
      enzo::print(Outfptr, "CollapsingCoolingCloudCentralTemperature         = {:f}\n",
                  CollapsingCoolingCloudCentralTemperature);
      enzo::print(Outfptr, "CollapsingCoolingCloudExternalTemperature         = {:f}\n",
                  CollapsingCoolingCloudExternalTemperature);

      enzo::print(Outfptr, "CollapsingCoolingCloudLambda         = {:f}\n",
                  CollapsingCoolingCloudLambda);
      enzo::print(Outfptr, "CollapsingCoolingCloudTotalEnergy         = {:f}\n",
                  CollapsingCoolingCloudTotalEnergy);
      enzo::print(Outfptr, "CollapsingCoolingCloudRadius         = {:f}\n",
                  CollapsingCoolingCloudRadius);
      enzo::print(Outfptr, "CollapsingCoolingCloudCenterPosition = {:f} {:f} {:f}\n",
                  CollapsingCoolingCloudCenterPosition, CollapsingCoolingCloudCenterPosition + 1,
                  CollapsingCoolingCloudCenterPosition + 2);

      enzo::print(Outfptr, "CollapsingCoolingCloudUseDensityFluctuations    = {}\n",
                  CollapsingCoolingCloudUseDensityFluctuations);
      enzo::print(Outfptr, "CollapsingCoolingCloudRandomSeed             = {}\n",
                  CollapsingCoolingCloudRandomSeed);
      enzo::print(Outfptr, "CollapsingCoolingCloudFluctuationLevel       = {:f}\n",
                  CollapsingCoolingCloudFluctuationLevel);

      // Echo ambient/outer multi-species initial mass fractions.
      enzo::print(Outfptr, "TestProblemInitialHIFraction  = {:f}\n", TestProblemData.HI_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHIIFraction  = {:f}\n", TestProblemData.HII_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHeIFraction  = {:f}\n", TestProblemData.HeI_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHeIIFraction  = {:f}\n",
                  TestProblemData.HeII_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHeIIIFraction  = {:f}\n",
                  TestProblemData.HeIII_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHMFraction  = {:f}\n", TestProblemData.HM_Fraction);
      enzo::print(Outfptr, "TestProblemInitialH2IFraction  = {:f}\n", TestProblemData.H2I_Fraction);
      enzo::print(Outfptr, "TestProblemInitialH2IIFraction  = {:f}\n",
                  TestProblemData.H2II_Fraction);
      enzo::print(Outfptr, "TestProblemInitialDIFraction  = {:f}\n", TestProblemData.DI_Fraction);
      enzo::print(Outfptr, "TestProblemInitialDIIFraction  = {:f}\n", TestProblemData.DII_Fraction);
      enzo::print(Outfptr, "TestProblemInitialHDIFraction  = {:f}\n", TestProblemData.HDI_Fraction);

      // Echo inner cloud multi-species initial mass fractions.
      enzo::print(Outfptr, "TestProblemInitialHIFractionInner  = {:f}\n",
                  TestProblemData.HI_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHIIFractionInner  = {:f}\n",
                  TestProblemData.HII_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHeIFractionInner  = {:f}\n",
                  TestProblemData.HeI_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHeIIFractionInner  = {:f}\n",
                  TestProblemData.HeII_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHeIIIFractionInner  = {:f}\n",
                  TestProblemData.HeIII_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHMFractionInner  = {:f}\n",
                  TestProblemData.HM_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialH2IFractionInner  = {:f}\n",
                  TestProblemData.H2I_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialH2IIFractionInner  = {:f}\n",
                  TestProblemData.H2II_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialDIFractionInner  = {:f}\n",
                  TestProblemData.DI_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialDIIFractionInner  = {:f}\n",
                  TestProblemData.DII_Fraction_Inner);
      enzo::print(Outfptr, "TestProblemInitialHDIFractionInner  = {:f}\n",
                  TestProblemData.HDI_Fraction_Inner);

      // Echo metallicity and optional multi-metal field fractions.
      enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                  TestProblemData.UseMetallicityField);
      enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                  TestProblemData.MetallicityField_Fraction);

      enzo::print(Outfptr, "TestProblemMultiMetals  = {}\n", TestProblemData.MultiMetals);
      enzo::print(Outfptr, "TestProblemInitialMultiMetalsField1Fraction  = {:f}\n",
                  TestProblemData.MultiMetalsField1_Fraction);
      enzo::print(Outfptr, "TestProblemInitialMultiMetalsField2Fraction  = {:f}\n",
                  TestProblemData.MultiMetalsField2_Fraction);

    }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

    if (debug) {
      enzo::print("Exiting CollapsingCoolingCloudInitialize\n");
      fflush(stdout);
    }

    return SUCCESS;
  }

  /*

This is the grid-by-grid initializer.

*/
  int InitializeGrid(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
    CollapsingCoolingCloudGrid *thisgrid = static_cast<CollapsingCoolingCloudGrid *>(thisgrid_orig);

    if (thisgrid->ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if (debug) {
      enzo::print("Entering CollapsingCoolingCloudInitializeGrid\n");
      fflush(stdout);
    }

    enzo::print("CollapsingCoolingCloudRadius = {:e}\n", this->CollapsingCoolingCloudRadius);
    enzo::print("CollapsingCoolingCloudCenterPosition = {:e} {:e} {:e}\n",
                this->CollapsingCoolingCloudCenterPosition[0],
                this->CollapsingCoolingCloudCenterPosition[1],
                this->CollapsingCoolingCloudCenterPosition[2]);
    enzo::print("CollapsingCoolingCloudLambda = {:e}\n", this->CollapsingCoolingCloudLambda);
    enzo::print("CollapsingCoolingCloudCentralDensity = {:e}\n",
                this->CollapsingCoolingCloudCentralDensity);

    /* declarations */

    int size = 1, dim, cellindex;

    for (dim = 0; dim < thisgrid->GridRank; dim++)
      size *= thisgrid->GridDimension[dim];

    FLOAT r, x, y, z, radius, xyradius, zdist;

    Real sintheta, costheta, omega;

    int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, MetalNum;

    int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;

    if (thisgrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
        FAIL) {
      enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
      ENZO_FAIL("");
    }

    if (MultiSpecies)
      if (thisgrid->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                          H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
      }

    int MetallicityField = FALSE;
    if ((MetalNum = FindField(Metallicity, thisgrid->FieldType, thisgrid->NumberOfBaryonFields)) !=
        -1)
      MetallicityField = TRUE;
    else
      MetalNum = 0;

    Real therandomfraction;

    if (CollapsingCoolingCloudRandomSeedInitialize == 0)
      mt_init(((unsigned int)CollapsingCoolingCloudRandomSeed));

    std::uint64_t therandominteger;

    /* set fields in the cylinder region */

    int index, jndex, i, j, k;
    Real outside_rho, outside_TE, outside_GE;

    outside_rho = thisgrid->BaryonField[DensNum][0];

    omega = CollapsingCoolingCloudLambda *
            sqrt(GravitationalConstant * numdens_of_r[0] / numdens_of_r[RADIUS_BINS - 1]) / 0.117;

    if (HydroMethod == 2) {  // ZEUS

      outside_TE = thisgrid->BaryonField[TENum][0];

    } else {  // PPM

      outside_TE = thisgrid->BaryonField[TENum][0];

      if (DualEnergyFormalism) {
        outside_GE = thisgrid->BaryonField[GENum][0];
      }

    }  // if(HydroMethod==2)

    int cell_radial_index;

    for (k = 0; k < thisgrid->GridDimension[2]; k++)
      for (j = 0; j < thisgrid->GridDimension[1]; j++)
        for (i = 0; i < thisgrid->GridDimension[0]; i++) {
          /* Compute position */
          x = y = z = 0.0;

          cellindex = i + j * thisgrid->GridDimension[0] +
                      k * thisgrid->GridDimension[0] * thisgrid->GridDimension[1];

          x = thisgrid->CellLeftEdge[0][i] + 0.5 * thisgrid->CellWidth[0][i];
          y = thisgrid->CellLeftEdge[1][j] + 0.5 * thisgrid->CellWidth[1][j];
          z = thisgrid->CellLeftEdge[2][k] + 0.5 * thisgrid->CellWidth[2][k];

          /* Find distance from center. */

          // it's REALLY r^2 right now
          xyradius = enzo::pow(x - CollapsingCoolingCloudCenterPosition[0], 2.0) +
                     enzo::pow(y - CollapsingCoolingCloudCenterPosition[1], 2.0);

          radius = xyradius + enzo::pow(z - CollapsingCoolingCloudCenterPosition[2], 2.0);

          xyradius = sqrt(xyradius);  // ok, now it's just xy-radius
          radius = sqrt(radius);      // ok, now it's just radius

          if (radius <= CollapsingCoolingCloudRadius) {
            for (int thisindex = 1; thisindex < RADIUS_BINS; thisindex++)
              if (radius_bins[thisindex - 1] <= radius && radius < radius_bins[thisindex])
                cell_radial_index = thisindex;

            therandomfraction = 1.0;

            if (CollapsingCoolingCloudUseDensityFluctuations) {
              therandominteger = mt_random();

              therandomfraction = Real((therandominteger % 32768)) / 32768.0;

              if (therandomfraction < 0.0 || therandomfraction > 1.0) {
                enzo::print(stderr, "yarr!  random number generator went bad!  {:e}\n",
                            therandomfraction);
                return FAIL;
              }

              therandomfraction =
                  1.0 + CollapsingCoolingCloudFluctuationLevel * (therandomfraction - 0.5);

              //printf(stderr,"therandomfraction = %e\n" FSYM,therandomfraction);
            }

            thisgrid->BaryonField[DensNum][cellindex] =
                therandomfraction * numdens_of_r[cell_radial_index];

            sintheta = (y - CollapsingCoolingCloudCenterPosition[1]) / xyradius;
            costheta = (x - CollapsingCoolingCloudCenterPosition[0]) / xyradius;

            // x,y, and maybe z velocity.
            thisgrid->BaryonField[Vel1Num][cellindex] = -1.0 * sintheta * omega * xyradius;

            thisgrid->BaryonField[Vel2Num][cellindex] = costheta * omega * xyradius;

            thisgrid->BaryonField[Vel3Num][cellindex] = 0.0;

            if (HydroMethod == 2) {
              // ZEUS
              thisgrid->BaryonField[TENum][cellindex] = T_of_r[cell_radial_index];

            } else {
              // PPM
              thisgrid->BaryonField[TENum][cellindex] =
                  T_of_r[cell_radial_index] +
                  0.5 * thisgrid->BaryonField[Vel1Num][cellindex] *
                      thisgrid->BaryonField[Vel1Num][cellindex] +
                  0.5 * thisgrid->BaryonField[Vel2Num][cellindex] *
                      thisgrid->BaryonField[Vel2Num][cellindex] +
                  0.5 * thisgrid->BaryonField[Vel3Num][cellindex] *
                      thisgrid->BaryonField[Vel3Num][cellindex];

              // gas energy (PPM dual energy formalims)
              if (DualEnergyFormalism)
                thisgrid->BaryonField[GENum][cellindex] = T_of_r[cell_radial_index];

            }  // if(HydroMethod == 2)

            // Set multispecies fields!
            // this attempts to set them such that species conservation is maintained,
            // using the method in CosmologySimulationInitializeGrid.C
            if (TestProblemData.MultiSpecies) {
              thisgrid->BaryonField[HIINum][cellindex] =
                  TestProblemData.HII_Fraction_Inner * thisgrid->BaryonField[DensNum][cellindex];

              thisgrid->BaryonField[HeIINum][cellindex] =
                  TestProblemData.HeII_Fraction_Inner * thisgrid->BaryonField[DensNum][cellindex];

              thisgrid->BaryonField[HeIIINum][cellindex] =
                  TestProblemData.HeIII_Fraction_Inner * thisgrid->BaryonField[DensNum][cellindex];

              thisgrid->BaryonField[HeINum][cellindex] =
                  (1.0 - TestProblemData.HydrogenFractionByMass) *
                      thisgrid->BaryonField[DensNum][cellindex] -
                  thisgrid->BaryonField[HeIINum][cellindex] -
                  thisgrid->BaryonField[HeIIINum][cellindex];

              if (TestProblemData.MultiSpecies > 1) {
                thisgrid->BaryonField[HMNum][cellindex] =
                    TestProblemData.HM_Fraction_Inner * thisgrid->BaryonField[HIINum][cellindex];

                thisgrid->BaryonField[H2INum][cellindex] =
                    TestProblemData.H2I_Fraction_Inner * thisgrid->BaryonField[0][cellindex];

                thisgrid->BaryonField[H2IINum][cellindex] =
                    TestProblemData.H2II_Fraction_Inner * 2.0 *
                    thisgrid->BaryonField[HIINum][cellindex];
              }

              // HI density is calculated by subtracting off the various ionized fractions
              // from the total
              thisgrid->BaryonField[HINum][cellindex] =
                  TestProblemData.HydrogenFractionByMass * thisgrid->BaryonField[0][cellindex] -
                  thisgrid->BaryonField[HIINum][cellindex];

              if (MultiSpecies > 1)
                thisgrid->BaryonField[HINum][cellindex] -=
                    (thisgrid->BaryonField[HMNum][cellindex] +
                     thisgrid->BaryonField[H2IINum][cellindex] +
                     thisgrid->BaryonField[H2INum][cellindex]);

              // Electron "density" (remember, this is a factor of m_p/m_e scaled from the 'normal'
              // density for convenience) is calculated by summing up all of the ionized species.
              // The factors of 0.25 and 0.5 in front of HeII and HeIII are to fix the fact that we're
              // calculating mass density, not number density (because the BaryonField values are 4x as
              // heavy for helium for a single electron)
              thisgrid->BaryonField[DeNum][cellindex] =
                  thisgrid->BaryonField[HIINum][cellindex] +
                  0.25 * thisgrid->BaryonField[HeIINum][cellindex] +
                  0.5 * thisgrid->BaryonField[HeIIINum][cellindex];

              if (MultiSpecies > 1)
                thisgrid->BaryonField[DeNum][cellindex] +=
                    0.5 * thisgrid->BaryonField[H2IINum][cellindex] -
                    thisgrid->BaryonField[HMNum][cellindex];

              // Set deuterium species (assumed to be a negligible fraction of the total, so not
              // counted in the conservation)
              if (TestProblemData.MultiSpecies > 2) {
                thisgrid->BaryonField[DINum][cellindex] = TestProblemData.DeuteriumToHydrogenRatio *
                                                          thisgrid->BaryonField[HINum][cellindex];
                thisgrid->BaryonField[DIINum][cellindex] =
                    TestProblemData.DeuteriumToHydrogenRatio *
                    thisgrid->BaryonField[HIINum][cellindex];
                thisgrid->BaryonField[HDINum][cellindex] =
                    0.75 * TestProblemData.DeuteriumToHydrogenRatio *
                    thisgrid->BaryonField[H2INum][cellindex];
              }

            }  // if(TestProblemData.MultiSpecies)

            if (TestProblemData.UseMetallicityField > 0 && MetalNum != FALSE)
              thisgrid->BaryonField[MetalNum][cellindex] =
                  thisgrid->BaryonField[DensNum][cellindex] *
                  TestProblemData.MetallicityField_Fraction;

            if (TestProblemData.UseMetallicityField) {
              thisgrid->BaryonField[MetalNum][cellindex] =
                  TestProblemData.MetallicityField_Fraction *
                  thisgrid->BaryonField[DensNum][cellindex];

              if (TestProblemData.MultiMetals) {
                thisgrid->BaryonField[MetalNum + 1][cellindex] =
                    TestProblemData.MultiMetalsField1_Fraction *
                    thisgrid->BaryonField[DensNum][cellindex];
                thisgrid->BaryonField[MetalNum + 2][cellindex] =
                    TestProblemData.MultiMetalsField2_Fraction *
                    thisgrid->BaryonField[DensNum][cellindex];
              }
            }  // if(TestProblemData.UseMetallicityField)

          }  // if (r <= CollapsingCoolingCloudRadius)
          else {  // set external density, temperature so it all doesn't fall apart.
            thisgrid->BaryonField[DensNum][cellindex] = numdens_of_r[RADIUS_BINS - 1];
            thisgrid->BaryonField[TENum][cellindex] = T_of_r[RADIUS_BINS - 1];
            if (DualEnergyFormalism)
              thisgrid->BaryonField[GENum][cellindex] = T_of_r[RADIUS_BINS - 1];

          }  // else if  (r <= CollapsingCoolingCloudRadius)

        }  // for (i = 0; i < GridDimension[0]; i++)

    if (debug) {
      enzo::print("Exiting CollapsingCoolingCloudInitialize\n");
      fflush(stdout);
    }

    return SUCCESS;
  }
};

//.. register:
namespace {
EnzoProblemType_creator_concrete<ProblemType_CollapsingCoolingCloud> collapsing_cooling_cloud(
    "CollapsingCoolingCloud");
}

// Integrate hydrostatic radial temperature and number-density profiles for a
// cored power-law cloud (n = n_core for r <= r_core, n0 * (r / r0)^-2.2 beyond,
// with n0 = 1e3 cm^-3, r0 = 1 pc, r_core = r0 * (n_core / n0)^(-1/2.2), and
// mu = 1.22) using 4th-order Runge-Kutta over RADIUS_BINS (2048) uniform steps.
// Inputs: `central_density` (cm^-3), `central_temperature` (K), `outer_radius`
// (pc). Outputs module globals `numdens_of_r` (cm^-3), `T_of_r` (K), and
// `radius_bins` (cm), plus profile parameters. Host-only startup routine;
// prints diagnostic rows directly to stdout without an MPI rank guard.
void calculate_radial_profiles(Real central_density, Real central_temperature, FLOAT outer_radius) {
  // user sets these
  n_core = central_density;  // n_H: particles/cc

  r_outer = outer_radius;          // pc
  T_center = central_temperature;  // Kelvin

  double dr, k1, k2, k3, k4, this_temperature;

  n0 = 1.0e+3;       // particles/cc
  r0 = 1.0 * pc_cm;  // in parsecs

  r_core = r0 * pow(n_core / n0, -1.0 / 2.2);

  enzo::print("n0,n_c, r0, r_c = {:e} {:e}    {:e} {:e}\n", n0, n_core, r0, r_core);

  dr = (r_outer - 0.0) * pc_cm / RADIUS_BINS;  // dr in cm

  this_temperature = T_center;

  this_radius = dr / 10.0;  // small starting radius (in cm)

  for (int i = 0; i < RADIUS_BINS; i++) {
    numdens_of_r[i] = radius_bins[i] = T_of_r[i] = -1.0;
  }

  enzo::print("{:e}    {:e}    {:e}\n", this_radius / pc_cm, this_temperature, n_of_r(this_radius));

  int counter = 0;

  T_of_r[counter] = this_temperature;           // Kelvin
  numdens_of_r[counter] = n_of_r(this_radius);  // particles/CC
  radius_bins[counter] = this_radius;           // in CGS
  counter++;

  while (this_radius <= r_outer * pc_cm && counter < RADIUS_BINS) {
    k1 = dTdr(this_radius, this_temperature);
    k2 = dTdr(this_radius + 0.5 * dr, this_temperature + 0.5 * dr * k1);
    k3 = dTdr(this_radius + 0.5 * dr, this_temperature + 0.5 * dr * k2);
    k4 = dTdr(this_radius + dr, this_temperature + dr * k3);

    this_temperature += (1.0 / 6.0) * dr * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    this_radius += dr;  // new radius

    T_of_r[counter] = this_temperature;           // Kelvin
    numdens_of_r[counter] = n_of_r(this_radius);  // particles/CC
    radius_bins[counter] = this_radius;           // in CGS

    enzo::print("{:e}    {:e}    {:e}   {:e}  {:e}  {}\n", this_radius / pc_cm, this_temperature,
                n_of_r(this_radius), dr, r_outer * pc_cm, counter);

    counter++;

  }  // while()
}

Real dTdr(Real r, Real T) {
  return (-1.0 * dn_dr(r) * (T / n_of_r(r)) - g_of_r(r) * mu * mh / kboltz);
}

Real n_of_r(Real r) {
  if (r <= r_core)
    return n_core;
  else
    return n0 * pow(r / r0, -2.2);
}

Real dn_dr(Real r) {
  if (r <= r_core)
    return 0.0;
  else
    return -2.2 * (n0 / r0) * pow(r / r0, -3.2);
}

Real g_of_r(Real r) {
  return -GravConst * Mass_of_r(r) / (r * r);
}

Real Mass_of_r(Real r) {
  if (r <= r_core)
    return ((4.0 / 3.0) * pi * pow(r, 3.0) * mu * mh * n_core);
  else
    return ((4.0 / 3.0) * pi * pow(r_core, 3.0) * mu * mh * n_core +
            5.0 * pi * mu * mh * n0 * pow(r0, 2.2) * (pow(r, 0.8) - pow(r_core, 0.8)));
}

#endif
