/***********************************************************************
/
/  EXPLODING CLOUD PROBLEM TYPE
/
/  written by: Elizabeth Tasker
/  date:       September, 2011
/
/  PURPOSE: Sedov-like explosion inside a dense cloud of gas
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
#include "phys_constants.h"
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

class ProblemType_ExplodingCloud;

class ExplodingCloudGrid : private grid {
  friend class ProblemType_ExplodingCloud;
};

Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
     VelocityUnits = 1.0, EnergyUnits = 1.0, TempToEnergyConversion = 1.0;
double MassUnits = 1.0;

class ProblemType_ExplodingCloud : public EnzoProblemType {
 private:
  FLOAT ExplodingCloudSubgridLeft, ExplodingCloudSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  FLOAT ExplodingCloudEnergyDumpPosition[MAX_DIMENSION];
  FLOAT ExplodingCloudCenterPosition[MAX_DIMENSION];

  FLOAT ExplodingCloudRadius;

  Real ExplodingCloudExternalDensity;
  Real ExplodingCloudInnerDensity;
  Real ExplodingCloudExternalTemperature;
  Real ExplodingCloudInnerTemperature;
  Real ExplodingCloudTotalInputEnergy;

 public:
  ProblemType_ExplodingCloud() : EnzoProblemType() {
    std::cout << "Creating problem type Exploding Cloud" << std::endl;
  }

  ~ProblemType_ExplodingCloud() {}

  virtual int InitializeFromRestart(HierarchyEntry &TopGrid, TopGridData &MetaData) {
    return SUCCESS;
  }

  // Purpose: Configures the ExplodingCloud Sedov-like dense-cloud explosion problem, sets unit
  // conversions, builds nested static subgrids, and initializes the cloud and energy dump.
  //
  // Physics & Units: Default cloud (radius 0.045, density 2.47e9, T=18 K) sits inside ambient
  // medium (density 8.83e6, T=6000 K) with total injected energy ExplodingCloudTotalInputEnergy
  // [erg]; TempToEnergyConversion = kboltz / ((Gamma - 1) * Mu * mh) / EnergyUnits maps K to
  // code specific internal energy.
  //
  // Algorithm Steps:
  //   Step 1: Set default cloud/ambient parameters and parse ExplodingCloud* inputs from fptr.
  //   Step 2: Compute code-to-CGS units and TempToEnergyConversion, then seed the uniform grid.
  //   Step 3: Construct nested subgrids up to MaximumRefinementLevel and initialize finest grid.
  //   Step 4: Register field labels and echo ExplodingCloud* parameters to Outfptr on rank 0.
  //
  // Residency & Invariants: Collective hierarchy setup across MPI ranks; Outfptr logging runs
  // on ROOT_PROCESSOR only. If NumberOfSubgridZones[0] == 0, stays a uniform ambient grid.
  virtual int InitializeSimulation(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
    if (debug) {
      enzo::print("Entering ExplodingCloudInitialize\n");
      fflush(stdout);
    }

    /* local declarations */

    char line[MAX_LINE_LENGTH];
    int dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      ExplodingCloudCenterPosition[dim] =
          0.5 * (DomainRightEdge[dim] - DomainLeftEdge[dim]);  // right in the middle of the box
      ExplodingCloudEnergyDumpPosition[dim] = 0.5 * (DomainRightEdge[dim] - DomainLeftEdge[dim]);
    }
    this->ExplodingCloudRadius = 0.045;                // [kpc]
    this->ExplodingCloudInnerDensity = 2.47e9;         // [Ms / kpc3] ~ 100 cm-3
    this->ExplodingCloudExternalDensity = 8.83e6;      // [Ms / kpc3] ~ 0.3 cm-3
    this->ExplodingCloudInnerTemperature = 18.0;       // [K]
    this->ExplodingCloudExternalTemperature = 6000.0;  // [K]
    this->ExplodingCloudTotalInputEnergy = 5e52;       // [ergs]

    /* set no subgrids by default. */

    this->ExplodingCloudSubgridLeft = 0.0;
    this->ExplodingCloudSubgridRight = 0.0;

    // Step 1: Read ExplodingCloud* problem parameters from fptr.
    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret = 0;

      /* read parameters */

      ret += enzo::read_param(line, "ExplodingCloudExternalDensity", ExplodingCloudExternalDensity);
      ret += enzo::read_param(line, "ExplodingCloudInnerDensity", ExplodingCloudInnerDensity);
      ret += enzo::read_param(line, "ExplodingCloudExternalTemperature",
                              ExplodingCloudExternalTemperature);
      ret +=
          enzo::read_param(line, "ExplodingCloudInnerTemperature", ExplodingCloudInnerTemperature);
      ret +=
          enzo::read_param(line, "ExplodingCloudTotalInputEnergy", ExplodingCloudTotalInputEnergy);
      ret += enzo::read_param(line, "ExplodingCloudRadius", ExplodingCloudRadius);
      ret += enzo::read_param(line, "ExplodingCloudSubgridLeft", ExplodingCloudSubgridLeft);
      ret += enzo::read_param(line, "ExplodingCloudSubgridRight", ExplodingCloudSubgridRight);
      ret += enzo::read_param_array(line, "ExplodingCloudEnergyDumpPosition",
                                    ExplodingCloudEnergyDumpPosition, 3);
      ret += enzo::read_param_array(line, "ExplodingCloudCenterPosition",
                                    ExplodingCloudCenterPosition, 3);

      /* if the line is suspicious, issue a warning */

      if (ret == 0 && strstr(line, "=") && strstr(line, "ExplodingCloud") && line[0] != '#' &&
          MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n",
                    line);

    }  // end input from parameter file

    // Step 2: Compute CGS unit factors, K-to-code energy scale, and ambient root grid.
    FLOAT Time = 0.0;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }
    EnergyUnits = enzo::pow(LengthUnits, 2.0) / enzo::pow(TimeUnits, 2.0);
    TempToEnergyConversion = kboltz / ((Gamma - 1.0) * Mu * mh);
    TempToEnergyConversion /=
        EnergyUnits;  // this times temperature gives you energy units in ENZO UNITS (K -> Enzo)

    Real ExternalEnergy = ExplodingCloudExternalTemperature * TempToEnergyConversion;
    Real ExternalVelocity[] = {0.0, 0.0, 0.0};
    Real ExternalBField[] = {0.0, 0.0, 0.0};

    this->InitializeUniformGrid(TopGrid.GridData, ExplodingCloudExternalDensity, ExternalEnergy,
                                ExternalEnergy, ExternalVelocity, ExternalBField);

    // Step 3: Allocate nested subgrids to resolve the initial cloud and explosion center.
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
                (ExplodingCloudSubgridRight - ExplodingCloudSubgridLeft) /
                ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
            int(enzo::pow(RefineBy, lev + 1));

      if (debug)
        enzo::print("ExplodingCloud:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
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
          LeftEdge[dim] = ExplodingCloudSubgridLeft;
          RightEdge[dim] = ExplodingCloudSubgridRight;
        }

        /* create a new subgrid and initialize it */

        Subgrid[lev]->GridData = this->CreateNewUniformGrid(
            TopGrid.GridData, MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0,
            ExplodingCloudExternalDensity, ExternalEnergy, ExternalEnergy, ExternalVelocity,
            ExternalBField);

        /* set up the initial explosion area on the finest resolution subgrid */

        if (lev == MaximumRefinementLevel - 1)
          if (this->InitializeGrid(Subgrid[lev]->GridData, TopGrid, MetaData) == FAIL) {
            ENZO_FAIL("Error in ExplodingCloudInitialize[Sub]Grid.");
          }

      } else {
        enzo::print("ExplodingCloud: single grid start-up.\n");
      }
    }

    this->FinalizeGrids(Subgrid, TopGrid, MetaData);

    // Step 4: Register field labels and write active parameters to Outfptr on rank 0.
    enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "ExplodingCloudInnerDensity         = {:f}\n",
                  ExplodingCloudInnerDensity);
      enzo::print(Outfptr, "ExplodingCloudExternalDensity         = {:f}\n",
                  ExplodingCloudExternalDensity);
      enzo::print(Outfptr, "ExplodingCloudInnerTemperature         = {:f}\n",
                  ExplodingCloudInnerTemperature);
      enzo::print(Outfptr, "ExplodingCloudExternalTemperature         = {:f}\n",
                  ExplodingCloudExternalTemperature);
      enzo::print(Outfptr, "ExplodingCloudRadius         = {:f}\n", ExplodingCloudRadius);
      enzo::print(Outfptr, "ExplodingCloudTotalInputEnergy         = {:f}\n",
                  ExplodingCloudTotalInputEnergy);
      enzo::print(Outfptr, "ExplodingCloudCenterPosition = {:f} {:f} {:f}\n",
                  ExplodingCloudCenterPosition, ExplodingCloudCenterPosition + 1,
                  ExplodingCloudCenterPosition + 2);
      enzo::print(Outfptr, "ExplodingCloudEnergyDumpPosition = {:f} {:f} {:f}\n",
                  ExplodingCloudEnergyDumpPosition, ExplodingCloudEnergyDumpPosition + 1,
                  ExplodingCloudEnergyDumpPosition + 2);

    }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

    if (debug) {
      enzo::print("Exiting ExplodingCloudInitialize. \n");
      fflush(stdout);
    }

    return SUCCESS;
  }

  /*
    
    This is the grid-by-grid initializer.

  */

  int InitializeGrid(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
    ExplodingCloudGrid *thisgrid = static_cast<ExplodingCloudGrid *>(thisgrid_orig);

    if (thisgrid->ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if (debug) {
      enzo::print("Entering ExplodingCloudInitializeGrid\n");
      fflush(stdout);
    }

    int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
    if (thisgrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
        FAIL)
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");

    /* declarations */

    int i, j, k, n = 0, size = 1, dim, cellindex;
    Real x, y, z, r, cellvolume = 1.0;

    // Calculate size of baryon field
    for (dim = 0; dim < thisgrid->GridRank; dim++) {
      size *= thisgrid->GridDimension[dim];
      cellvolume *= thisgrid->CellWidth[dim][0];
    }

    // Iterative over grid cells putting in cloud
    for (k = 0; k < thisgrid->GridDimension[2]; k++)
      for (j = 0; j < thisgrid->GridDimension[1]; j++)
        for (i = 0; i < thisgrid->GridDimension[0]; i++, n++) {
          // Physical position from cloud center
          x = thisgrid->CellLeftEdge[0][i] + 0.5 * thisgrid->CellWidth[0][i] -
              ExplodingCloudCenterPosition[0];
          y = thisgrid->CellLeftEdge[1][j] + 0.5 * thisgrid->CellWidth[1][j] -
              ExplodingCloudCenterPosition[1];
          z = thisgrid->CellLeftEdge[2][k] + 0.5 * thisgrid->CellWidth[2][k] -
              ExplodingCloudCenterPosition[2];

          r = sqrt(x * x + y * y + z * z);

          if (r <= ExplodingCloudRadius) {
            // Inside cloud

            thisgrid->BaryonField[DensNum][n] = ExplodingCloudInnerDensity;
            thisgrid->BaryonField[TENum][n] =
                ExplodingCloudInnerTemperature * TempToEnergyConversion;
            if (DualEnergyFormalism)
              thisgrid->BaryonField[GENum][n] =
                  ExplodingCloudInnerTemperature * TempToEnergyConversion;

          }  // end if inside cloud

          for (dim = 0; dim < thisgrid->GridRank; dim++)
            thisgrid->BaryonField[Vel1Num + dim][n] = 0.0;

        }  // end loop over grid

    // Add in the energy dump

    i = int(thisgrid->GridDimension[0] *
            (ExplodingCloudEnergyDumpPosition[0] - thisgrid->GridLeftEdge[0]) /
            (thisgrid->GridRightEdge[0] - thisgrid->GridLeftEdge[0]));
    j = int(thisgrid->GridDimension[1] *
            (ExplodingCloudEnergyDumpPosition[1] - thisgrid->GridLeftEdge[1]) /
            (thisgrid->GridRightEdge[1] - thisgrid->GridLeftEdge[1]));
    k = int(thisgrid->GridDimension[2] *
            (ExplodingCloudEnergyDumpPosition[2] - thisgrid->GridLeftEdge[2]) /
            (thisgrid->GridRightEdge[2] - thisgrid->GridLeftEdge[2]));
    n = i + j * thisgrid->GridDimension[0] +
        k * thisgrid->GridDimension[0] * thisgrid->GridDimension[1];

    thisgrid->BaryonField[TENum][n] = ExplodingCloudTotalInputEnergy / EnergyUnits / MassUnits /
                                      (thisgrid->BaryonField[DensNum][n] * cellvolume);
    if (DualEnergyFormalism)
      thisgrid->BaryonField[GENum][n] = ExplodingCloudTotalInputEnergy / EnergyUnits / MassUnits /
                                        (thisgrid->BaryonField[DensNum][n] * cellvolume);

    if (debug) {
      enzo::print("Exiting CollapsingCoolingCloudInitialize\n");
      fflush(stdout);
    }

    return SUCCESS;
  }
};

//.. register:
namespace {
EnzoProblemType_creator_concrete<ProblemType_ExplodingCloud> exploding_cloud("ExplodingCloud");
}

#endif
