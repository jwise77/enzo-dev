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
#include "phys_constants.h"

class ProblemType_CollapsingCoolingCloud;

class CollapsingCoolingCloudGrid : private grid {
  friend class ProblemType_CollapsingCoolingCloud;
};

Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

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
  Eint CollapsingCoolingCloudUseDensityFluctuations;
  Eint CollapsingCoolingCloudRandomSeedInitialize;
  Eint CollapsingCoolingCloudRandomSeed;
  Real CollapsingCoolingCloudFluctuationLevel;

 public:
  ProblemType_CollapsingCoolingCloud() : EnzoProblemType() {
    std::cout << "Creating problem type Collapsing Cloud" << std::endl;
  }

  ~ProblemType_CollapsingCoolingCloud() {}

  virtual Eint InitializeFromRestart(HierarchyEntry &TopGrid, TopGridData &MetaData) {
    return SUCCESS;
  }

  virtual Eint InitializeSimulation(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData) {
    if (debug) {
      enzo::print("Entering CollapsingCoolingCloudInitialize\n");
      fflush(stdout);
    }

    char *DensName = "Density";
    char *TEName = "TotalEnergy";
    char *GEName = "GasEnergy";
    char *Vel1Name = "x-velocity";
    char *Vel2Name = "y-velocity";
    char *Vel3Name = "z-velocity";
    char *ElectronName = "Electron_Density";
    char *HIName = "HI_Density";
    char *HIIName = "HII_Density";
    char *HeIName = "HeI_Density";
    char *HeIIName = "HeII_Density";
    char *HeIIIName = "HeIII_Density";
    char *HMName = "HM_Density";
    char *H2IName = "H2I_Density";
    char *H2IIName = "H2II_Density";
    char *DIName = "DI_Density";
    char *DIIName = "DII_Density";
    char *HDIName = "HDI_Density";
    char *MetalName = "Metal_Density";
    char *ExtraNames[2] = {"Z_Field1", "Z_Field2"};

    /* local declarations */

    char line[MAX_LINE_LENGTH];
    Eint i, j, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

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

      ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
      ret +=
          enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
      ret +=
          enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialHMFraction", TestProblemData.HM_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialH2IFraction", TestProblemData.H2I_Fraction);
      ret +=
          enzo::read_param(line, "TestProblemInitialH2IIFraction", TestProblemData.H2II_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialDIFraction", TestProblemData.DI_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialDIIFraction", TestProblemData.DII_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialHDIFraction", TestProblemData.HDI_Fraction);

      ret += enzo::read_param(line, "TestProblemInitialHIFractionInner",
                              TestProblemData.HI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHIIFractionInner",
                              TestProblemData.HII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHeIFractionInner",
                              TestProblemData.HeI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHeIIFractionInner",
                              TestProblemData.HeII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHeIIIFractionInner",
                              TestProblemData.HeIII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHMFractionInner",
                              TestProblemData.HM_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialH2IFractionInner",
                              TestProblemData.H2I_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialH2IIFractionInner",
                              TestProblemData.H2II_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialDIFractionInner",
                              TestProblemData.DI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialDIIFractionInner",
                              TestProblemData.DII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHDIFractionInner",
                              TestProblemData.HDI_Fraction_Inner);

      ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                              TestProblemData.UseMetallicityField);
      ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                              TestProblemData.MetallicityField_Fraction);

      ret += enzo::read_param(line, "TestProblemMultiMetals", TestProblemData.MultiMetals);
      ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField1Fraction",
                              TestProblemData.MultiMetalsField1_Fraction);
      ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField2Fraction",
                              TestProblemData.MultiMetalsField2_Fraction);

      /* if the line is suspicious, issue a warning */

      if (ret == 0 && strstr(line, "=") &&
          (strstr(line, "CollapsingCoolingCloud") || strstr(line, "TestProblem")) &&
          line[0] != '#' && MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                    line);

    }  // end input from parameter file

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
    for (Eint i = 0; i < RADIUS_BINS; i++) {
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

    /* Create as many subgrids as there are refinement levels
         needed to resolve the initial explosion region upon the start-up. */

    HierarchyEntry **Subgrid;
    if (MaximumRefinementLevel > 0)
      Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

    /* Create new HierarchyEntries. */

    Eint lev;
    for (lev = 0; lev < MaximumRefinementLevel; lev++)
      Subgrid[lev] = new HierarchyEntry;

    for (lev = 0; lev < MaximumRefinementLevel; lev++) {
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        NumberOfSubgridZones[dim] =
            enzo::nint(
                (CollapsingCoolingCloudSubgridRight - CollapsingCoolingCloudSubgridLeft) /
                ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
            Eint(enzo::pow(RefineBy, lev + 1));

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

    /* set up field names and units -- NOTE: these absolutely MUST be in 
         the same order that they are in Grid_InitializeUniformGrids.C, or 
         else you'll find out that data gets written into incorrectly-named
         fields.  Just FYI. */

    i = 0;
    DataLabel[i++] = DensName;
    DataLabel[i++] = TEName;
    if (DualEnergyFormalism)
      DataLabel[i++] = GEName;
    DataLabel[i++] = Vel1Name;

    if (MetaData.TopGridRank > 1)
      DataLabel[i++] = Vel2Name;

    if (MetaData.TopGridRank > 2)
      DataLabel[i++] = Vel3Name;

    if (TestProblemData.MultiSpecies) {
      DataLabel[i++] = ElectronName;
      DataLabel[i++] = HIName;
      DataLabel[i++] = HIIName;
      DataLabel[i++] = HeIName;
      DataLabel[i++] = HeIIName;
      DataLabel[i++] = HeIIIName;
      if (TestProblemData.MultiSpecies > 1) {
        DataLabel[i++] = HMName;
        DataLabel[i++] = H2IName;
        DataLabel[i++] = H2IIName;
      }
      if (TestProblemData.MultiSpecies > 2) {
        DataLabel[i++] = DIName;
        DataLabel[i++] = DIIName;
        DataLabel[i++] = HDIName;
      }
    }

    if (TestProblemData.UseMetallicityField) {
      DataLabel[i++] = MetalName;

      if (TestProblemData.MultiMetals) {
        DataLabel[i++] = ExtraNames[0];
        DataLabel[i++] = ExtraNames[1];
      }
    }

    for (j = 0; j < i; j++)
      DataUnits[j] = NULL;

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
  Eint InitializeGrid(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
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

    Eint size = 1, dim, cellindex;

    for (dim = 0; dim < thisgrid->GridRank; dim++)
      size *= thisgrid->GridDimension[dim];

    FLOAT r, x, y, z, radius, xyradius, zdist;

    Real sintheta, costheta, omega;

    Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, MetalNum;

    Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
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

    Eint MetallicityField = FALSE;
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

    Eint index, jndex, i, j, k;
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

    Eint cell_radial_index;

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
            for (Eint thisindex = 1; thisindex < RADIUS_BINS; thisindex++)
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

  for (Eint i = 0; i < RADIUS_BINS; i++) {
    numdens_of_r[i] = radius_bins[i] = T_of_r[i] = -1.0;
  }

  enzo::print("{:e}    {:e}    {:e}\n", this_radius / pc_cm, this_temperature, n_of_r(this_radius));

  Eint counter = 0;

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
